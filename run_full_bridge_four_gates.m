function run_full_bridge_four_gates
% Verify a resistive-load MOSFET bridge with four explicit gate signals.
out = fullfile(fileparts(mfilename('fullpath')),'simulink_results');
if ~isfolder(out), mkdir(out); end
mdl = 'mosfet_full_bridge_four_gates';
if bdIsLoaded(mdl), close_system(mdl,0); end
load_system('simulink');
new_system(mdl);
cleanup = onCleanup(@() close_system(mdl,0));
Ts = 0.25e-6; T = 1e-3; samples = round(T/Ts);
R = 32.77; Rds = 0.075; Ud = 100;
ws = get_param(mdl,'ModelWorkspace');
assignin(ws,'R',R); assignin(ws,'Rds',Rds); assignin(ws,'Ud',Ud);
set_param(mdl,'SolverType','Fixed-step','Solver','FixedStepDiscrete', ...
    'FixedStep',num2str(Ts),'StopTime','0.012','ReturnWorkspaceOutputs','on');

for s = 1:4
    y = 42+76*(s-1);
    block(mdl,'Sources/Pulse Generator',sprintf('Gate S%d',s),[34 y 119 y+36], ...
        'PulseType','Sample based','Amplitude','1','Period',num2str(samples), ...
        'SampleTime',num2str(Ts));
end
block(mdl,'Math Operations/Product','Positive path S1 S4',[223 56 261 105],'Inputs','**');
block(mdl,'Math Operations/Product','Negative path S2 S3',[223 187 261 236],'Inputs','**');
block(mdl,'Math Operations/Sum','Path difference',[324 118 364 174],'Inputs','+-');
block(mdl,'Math Operations/Gain','Load current',[425 119 523 173],'Gain','Ud/(R+2*Rds)');
block(mdl,'Math Operations/Gain','Load voltage',[581 58 639 96],'Gain','R');
block(mdl,'Math Operations/Product','Instantaneous power',[704 119 738 174],'Inputs','**');
block(mdl,'Signal Routing/Mux','Log channels',[808 46 818 367],'Inputs','7');
block(mdl,'Sinks/Scope','Scope',[893 106 941 145]);
block(mdl,'Sinks/To Workspace','Sample record',[874 210 960 249], ...
    'VariableName','observations','SaveFormat','Structure With Time');

links = {
    'Gate S1/1','Positive path S1 S4/1'; 'Gate S4/1','Positive path S1 S4/2';
    'Gate S2/1','Negative path S2 S3/1'; 'Gate S3/1','Negative path S2 S3/2';
    'Positive path S1 S4/1','Path difference/1'; 'Negative path S2 S3/1','Path difference/2';
    'Path difference/1','Load current/1'; 'Load current/1','Load voltage/1';
    'Load voltage/1','Instantaneous power/1'; 'Load current/1','Instantaneous power/2';
    'Log channels/1','Scope/1'; 'Log channels/1','Sample record/1'};
for j = 1:size(links,1)
    add_line(mdl,links{j,1},links{j,2},'autorouting','on');
end
channels = {'Gate S1','Gate S2','Gate S3','Gate S4', ...
    'Load voltage','Load current','Instantaneous power'};
for j = 1:numel(channels)
    add_line(mdl,[channels{j} '/1'],sprintf('Log channels/%d',j),'autorouting','on');
end

settings = [2 4 8];
labels = {'dead_2us','nominal','dead_8us'};
captureEnabled = ~isempty(getenv('SIMULINK_CAPTURE_HELPER'));
rows = zeros(3,9);
edges = zeros(73,3);
tx = (-24:48).'*Ts*1e6;
for j = 1:numel(settings)
    gap = round(settings(j)*1e-6/Ts);
    configureGates(mdl,samples,gap);
    result = sim(mdl);
    y = result.get('observations');
    t = y.time(:); w = y.signals.values;
    total = size(w,1); k = total-8*samples:total-1;
    gates = w(:,1:4);
    assert(all(gates(:,1)+gates(:,2)<=1) && all(gates(:,3)+gates(:,4)<=1));
    assert(all(gates(:,1)==gates(:,4)) && all(gates(:,2)==gates(:,3)));
    rise = find(diff(gates(:,1))>0)+1;
    hz = 1/mean(diff(t(rise)));
    off_us = sum(all(gates(k,:)==0,2))*Ts*1e6/16;
    u = w(k,5); i = w(k,6); p = w(k,7);
    assert(abs(hz-1000)<1e-8 && abs(off_us-settings(j))<1e-9);
    assert(all(abs(p-u.*i)<1e-9));
    rows(j,:) = [R,Rds,off_us,hz,max(u),sqrt(mean(u.^2)),sqrt(mean(i.^2)),mean(p),max(abs(i))];
    edge = total-samples/2; % End of positive conduction in the final cycle.
    edgeIndex = edge-24:edge+48;
    edges(:,j) = w(edgeIndex,5);
    if settings(j)==4
        assert(abs(mean(p)-300)<0.05);
        fields = {'t_s','g1','g2','g3','g4','u_V','i_A','p_W'};
        writetable(array2table([t(k),w(k,:)],'VariableNames',fields), ...
            fullfile(out,'nominal_samples.csv'));
        if captureEnabled
            waveform(out,t,w,total-2*samples:total,'Rated waveforms','nominal_window',false);
            waveform(out,t,w,edgeIndex,'Four-gate commutation','dead_time_window',true);
        end
    end
end
configureGates(mdl,samples,round(4e-6/Ts));
save_system(mdl,fullfile(out,[mdl '.slx']));
names = {'R_ohm','Ron_ohm','Dead_us','Frequency_Hz','Upeak_V','Urms_V','Irms_A','Pavg_W','Ipeak_A'};
summary = addvars(array2table(rows,'VariableNames',names),string(labels(:)), ...
    'Before',1,'NewVariableNames','Case');
writetable(summary,fullfile(out,'summary.csv'));
disp(summary);
if captureEnabled
    open_system(mdl);
    set_param(mdl,'Location',[74 86 1440 855],'ZoomFactor','FitSystem');
    snap(mdl,fullfile(out,'model_window.png'));
    schematic(out,R);
    compare(out,tx,edges,rows(:,8),settings);
end
end

function configureGates(mdl,samples,gap)
for s = 1:4
    negative = (s==2 || s==3);
    set_param(sprintf('%s/Gate S%d',mdl,s),'PulseWidth',num2str(samples/2-gap), ...
        'PhaseDelay',num2str(gap+negative*samples/2));
end
end

function waveform(out,t,w,idx,heading,filename,focus)
name = ['MATLAB - Four-gate bridge - ' heading];
f = figure('Name',name,'NumberTitle','off','Color','w','Position',[90 110 1100 710]);
clean = onCleanup(@() close(f));
layout = tiledlayout(f,4,1,'TileSpacing','compact','Padding','compact');
if focus
    x = (t(idx)-t(idx(25)))*1e6; timeLabel = 'Time relative to turn-off (us)';
else
    x = (t(idx)-t(idx(1)))*1e3; timeLabel = 'Time over the last two periods (ms)';
end
title(layout,heading);
ax=nexttile(layout); hold(ax,'on');
for s = 1:4
    stairs(ax,x,1.55*(4-s)+w(idx,s),'LineWidth',1.4);
end
yticks(ax,[0.5 2.05 3.60 5.15]); yticklabels(ax,{'S4','S3','S2','S1'});
ylim(ax,[-.25 6.05]); ylabel(ax,'Gates'); xlim(ax,x([1 end])); grid(ax,'on');
if focus, xline(ax,[0 4],':k'); end
labels = {'u_{AB} (V)','i_R (A)','p_R (W)'};
for j = 1:3
    ax = nexttile(layout);
    stairs(ax,x,w(idx,4+j),'LineWidth',1.45,'Color',[0.07 0.35 0.50]);
    ylabel(ax,labels{j}); grid(ax,'on'); xlim(ax,x([1 end]));
    if focus, xline(ax,[0 4],':k'); end
end
xlabel(layout,timeLabel);
snap(name,fullfile(out,[filename '.png']));
end

function compare(out,tx,edges,watts,dead)
name = 'MATLAB - Dead-time comparison';
f = figure('Name',name,'NumberTitle','off','Color','w','Position',[88 120 1100 670]);
clean = onCleanup(@() close(f));
layout = tiledlayout(f,2,1,'Padding','compact');
title(layout,'Same 100 V source and 32.77 ohm load');
ax = nexttile(layout); hold(ax,'on');
lineStyles = {'-','--',':'};
for j = 1:numel(dead)
    stairs(ax,tx,edges(:,j),lineStyles{j},'LineWidth',2,'DisplayName',sprintf('%g us',dead(j)));
end
legend(ax,'Location','southwest'); xlabel(ax,'Time relative to turn-off (us)');
ylabel(ax,'Load voltage (V)'); grid(ax,'on'); xlim(ax,tx([1 end]));
ax = nexttile(layout);
plot(ax,dead,watts,'o-','LineWidth',1.8,'MarkerSize',7);
for j = 1:numel(dead)
    text(ax,dead(j)+.10,watts(j)+.18,sprintf('%.3f W',watts(j)),'FontSize',11);
end
xlim(ax,[1 9]); ylim(ax,[296.5 302.5]); grid(ax,'on');
xlabel(ax,'Dead time per transition (us)'); ylabel(ax,'Average load power (W)');
snap(name,fullfile(out,'comparison_window.png'));
end

function schematic(out,R)
name = 'MATLAB - Four-gate bridge circuit';
f = figure('Name',name,'NumberTitle','off','Color','w','Position',[90 155 1115 570]);
clean = onCleanup(@() close(f));
ax = axes(f,'Position',[.05 .07 .90 .84]); hold(ax,'on');
axis(ax,'equal'); axis(ax,[-.8 12.8 -.55 6.7]); axis(ax,'off');
title(ax,'Single-phase bridge and resistive load','FontSize',17,'FontWeight','bold');
rail = [0.05 0.23 0.35]; component = [0.17 0.19 0.22];
wire = @(x,y) plot(ax,x,y,'Color',rail,'LineWidth',2);
label = @(x,y,s) text(ax,x,y,s,'FontSize',13,'Color',component,'Interpreter','tex');
wire([0 11],[6 6]); wire([0 11],[0 0]);
wire([0 0],[6 3.50]); wire([0 0],[2.50 0]);
a = linspace(0,2*pi,100); wire(.5*cos(a),3+.5*sin(a));
label(-.11,3.25,'+'); label(-.07,2.76,'-'); label(.68,3.10,'100 V DC');
for x = [3.8 10.1]
    wire([x x],[6 5]); wire([x x],[4 2]); wire([x x],[1 0]);
    for y = [4.5 1.5]
        wire([x x-.20 x-.20],[y+.5 y+.5 y+.28]);
        wire([x-.20 x-.20 x],[y-.28 y-.5 y-.5]);
        for o = [-.24 0 .24], wire([x-.20 x-.20],[y+o-.08 y+o+.08]); end
        wire([x-.40 x-.40],[y-.29 y+.29]); wire([x-.90 x-.40],[y y]);
        xd=x+.37;
        wire([x xd xd],[y+.5 y+.5 y+.12]); wire([x xd xd],[y-.5 y-.5 y-.13]);
        wire(xd+[-.14 .14],y+[.12 .12]); wire(xd+[-.14 .14 0 -.14],y+[-.13 -.13 .10 -.13]);
    end
end
wire([3.8 5.4],[3 3]); wire([8.65 10.1],[3 3]);
wire([5.4 5.7 6.0 6.3 6.6 6.9 7.2 7.5 7.8 8.1 8.4 8.65], ...
    [3 3.29 2.71 3.29 2.71 3.29 2.71 3.29 2.71 3.29 2.71 3]);
label(5.75,3.73,sprintf('R = %.2f \\Omega',R)); label(3.56,2.56,'A'); label(10.23,2.90,'B');
label(5.72,2.30,'+        u_{AB}        -'); label(11.24,6,'P'); label(11.24,0,'N');
label(2.30,4.5,'S_1'); label(2.30,1.5,'S_2'); label(8.60,4.5,'S_3'); label(8.60,1.5,'S_4');
plot(ax,[3.8 10.1 3.8 10.1 3.8 10.1],[6 6 3 3 0 0],'.','Color',rail,'MarkerSize',19);
snap(name,fullfile(out,'circuit_window.png'));
end

function block(mdl,source,name,pos,varargin)
add_block(['simulink/' source],[mdl '/' name],'Position',pos,varargin{:});
end

function snap(titleText,file)
drawnow; pause(0.7);
helper = getenv('SIMULINK_CAPTURE_HELPER');
[status,message] = system(sprintf('bash "%s" "%s" "%s"',helper,titleText,file));
assert(status==0,'Window capture failed: %s',message);
end
