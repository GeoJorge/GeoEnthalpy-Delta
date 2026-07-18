% make_Figure4_1D_3MB_verification.m
% Numerical model always runs. Analytical curves are shown only when the
% requested parameters admit the active three-moving-boundary solution.

clear; close all; clc; clear classes;
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir,'-begin'); rehash;
corePath=which('geoenthalpy1d');
if isempty(corePath) || ~strcmpi(fileparts(corePath),scriptDir)
    error('This script must use geoenthalpy1d.m from the same folder. MATLAB found: %s',corePath);
end
if ~strcmp(geoenthalpy1d.version(),'1.0.0')
    error('Unexpected geoenthalpy1d version: %s',geoenthalpy1d.version());
end
outDir = fullfile(scriptDir,'output');
if ~exist(outDir,'dir'); mkdir(outDir); end

% =========================================================================
% USER INPUTS -- all values are nondimensional and beta-normalized
% =========================================================================
cases = cell(1,4);
cases{1} = makeCase('(a) Square-root sea-level rise',0.50,0.40,3.00,+0.10,1.0,2.0,NaN,[0.90;0.17;0.30]);
cases{2} = makeCase('(b) Square-root sea-level fall',0.50,0.40,3.00,-0.10,1.0,2.0,NaN,[0.70;0.35;0.50]);
cases{3} = makeCase('(c) Low-threshold prism geometry',0.50,0.00,1.25,0.00,1.0,1.50,1.50,[0.60;0.35;1.00]);
cases{4} = makeCase('(d) Finite-threshold prism geometry',0.50,0.40,3.00,0.00,1.0,1.50,1.50,[0.80;0.25;0.38]);

dx = 0.01; cfl = 0.25; saveDt = 0.02; hTol = 1e-8;
% =========================================================================

fig = figure('Color','w','Position',[80 80 1220 920]);
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
plotTrajectory(nexttile,cases{1},dx,cfl,saveDt,hTol);
plotTrajectory(nexttile,cases{2},dx,cfl,saveDt,hTol);
plotProfile(nexttile,cases{3},dx,cfl,hTol);
plotProfile(nexttile,cases{4},dx,cfl,hTol);
title(tl,' '); % Overall title omitted; supplied by manuscript caption.

try
    exportgraphics(fig,fullfile(outDir,'Figure4_1D_3MB_verification.png'),'Resolution',300);
    exportgraphics(fig,fullfile(outDir,'Figure4_1D_3MB_verification.pdf'),'ContentType','vector');
catch
    saveas(fig,fullfile(outDir,'Figure4_1D_3MB_verification.png'));
end
fprintf('Saved Figure 4 to %s\n',outDir);

function c=makeCase(panel,Rab,Ctop,Cfore,lambdaZ,Rnu,tEnd,tProfile,guess)
c=struct('panel',panel,'Rab',Rab,'Ctop',Ctop,'Cfore',Cfore,'lambdaZ',lambdaZ, ...
    'Rnu',Rnu,'tEnd',tEnd,'tProfile',tProfile,'guess',guess);
end

function p=makeParams(c)
p.Rab=c.Rab; p.Ctop=c.Ctop; p.Cfore=c.Cfore; p.Dtop=1; p.Dfore=c.Rnu;
p.sea_kind='sqrt'; p.lambda_z=c.lambdaZ; p.Z0=0;
end

function g=makeGrid(tEnd,xMin,xMax,dx,cfl,saveDt,hTol)
g=struct('x_min',xMin,'x_max',xMax,'dx',dx,'t_end',tEnd,'cfl',cfl,'save_dt',saveDt,'h_tol',hTol);
end

function noteUnavailable(ax,msg)
text(ax,0.03,0.96,sprintf('analytical branch unavailable\nnumerical solution shown'), ...
    'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
    'FontSize',8,'BackgroundColor','w','EdgeColor',[0.6 0.6 0.6],'Margin',3);
warning('%s',msg);
end

function plotTrajectory(ax,c,dx,cfl,saveDt,hTol)
p=makeParams(c); g=makeGrid(c.tEnd,-7,8,dx,cfl,saveDt,hTol);
num=geoenthalpy1d.simulate(p,g,[]);
[sol,ok,msg]=geoenthalpy1d.trySolve3MB(c.Rab,c.Ctop,c.Cfore,c.lambdaZ,c.Rnu,c.guess);
cols=[0 0.447 0.741;0.850 0.325 0.098;0 0.620 0.450]; hold(ax,'on');
if ok
    [ra,sa,ua]=geoenthalpy1d.trajectories3MB(sol,num.times);
    plot(ax,num.times,ra,'Color',cols(1,:),'LineWidth',2);
    plot(ax,num.times,sa,'Color',cols(2,:),'LineWidth',2);
    plot(ax,num.times,ua,'Color',cols(3,:),'LineWidth',2);
else
    noteUnavailable(ax,msg);
end
skip=max(1,round(numel(num.times)/34)); ii=1:skip:numel(num.times);
plot(ax,num.times(ii),num.abt(ii),'o','Color',cols(1,:),'MarkerSize',4.2);
plot(ax,num.times(ii),num.shoreline(ii),'o','Color',cols(2,:),'MarkerSize',4.2);
plot(ax,num.times(ii),num.toe(ii),'o','Color',cols(3,:),'MarkerSize',4.2);
yline(ax,0,'Color',[0.78 0.78 0.78]); grid(ax,'on');
title(ax,c.panel,'FontWeight','normal'); xlabel(ax,'time, t'); ylabel(ax,'boundary position');
if ok
    legend(ax,{'ABT analytical','SH analytical','TOE analytical','ABT numerical','SH numerical','TOE numerical'},'Location','best');
else
    legend(ax,{'ABT numerical','SH numerical','TOE numerical'},'Location','best');
end
end

function plotProfile(ax,c,dx,cfl,hTol)
t=c.tProfile; p=makeParams(c); g=makeGrid(t,-4,4,dx,cfl,t,hTol);
num=geoenthalpy1d.simulate(p,g,t);
[sol,ok,msg]=geoenthalpy1d.trySolve3MB(c.Rab,c.Ctop,c.Cfore,c.lambdaZ,c.Rnu,c.guess);
hold(ax,'on');
if ok
    [xa,ha]=geoenthalpy1d.profile3MB(sol,t,700); plot(ax,xa,ha,'Color',[0 0.447 0.741],'LineWidth',2.2);
else
    noteUnavailable(ax,msg);
end
idx=find(num.x>-3.1 & num.x<3.1); idx=idx(1:5:end);
plot(ax,num.x(idx),num.eta(end,idx),'o','Color',[0.850 0.325 0.098],'MarkerSize',3.2);
plot(ax,num.x,num.E,'--','Color',[0.45 0.45 0.45],'LineWidth',1.1);
yline(ax,geoenthalpy1d.seaLevel(p,t),':','Color',[0.2 0.2 0.2],'LineWidth',1.1);
xlim(ax,[-3 3]); ylim(ax,[-3 3]); grid(ax,'on');
title(ax,c.panel,'FontWeight','normal'); xlabel(ax,'distance, x'); ylabel(ax,'elevation, eta');
if ok; legend(ax,{'analytical','numerical','basement','sea level'},'Location','best');
else; legend(ax,{'numerical','basement','sea level'},'Location','best'); end
end
