% make_Figure7_2D_constant_SLR.m
% Figure 7 using the shared geoenthalpy2d core. Numerical evolution,
% feeder-associated connectivity, boundary extraction, phase detection, and
% QA diagnostics are centralized in geoenthalpy2d.m.

clear; close all; clc;

% Repository path guard: use the shared core in this folder, not an older
% copy elsewhere on the MATLAB path.
clear classes;
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir,'-begin');
rehash;
corePath = which('geoenthalpy2d');
if isempty(corePath) || ~strcmpi(fileparts(corePath),scriptDir)
    error('This script must use %s from the same folder. MATLAB found: %s', 'geoenthalpy2d.m', corePath);
end
if ~strcmp(geoenthalpy2d.version(),'1.0.0')
    error('Unexpected geoenthalpy2d version: %s', geoenthalpy2d.version());
end

scriptDir=fileparts(mfilename('fullpath')); outDir=fullfile(scriptDir,'output'); if ~exist(outDir,'dir'); mkdir(outDir); end
% USER INPUTS: direct nondimensional, beta-normalized values.
p.name='2D constant SLR'; p.Qin=0.6363636364; p.feeder_width=1.05;
p.Ctop_x=0.0772727273; p.Ctop_y=0.3863636364; p.Cfore_x=4.0909090909; p.Cfore_y=4.0909090909;
p.Dtop_x=1; p.Dtop_y=1; p.Dfore_x=1; p.Dfore_y=1;
p.sea_level=struct('kind','linear','value0',0,'rate',0.2272727273);
g=struct('x_min',-8,'x_max',5,'y_min',-3,'y_max',3,'dx',0.075,'dy',0.075,'t_end',12,'cfl',0.40,'save_dt',0.10,'h_tol',1e-7);

result=geoenthalpy2d.simulate(p,g,true);
diag=geoenthalpy2d.constantSlrDiagnostics(result); stages=diag.stage_indices;

fig=figure('Color','w','Position',[60 60 1280 920]); tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
nexttile; plotPhysicalTrajectories(gca,result,diag);
nexttile; plotPhysicalPlanform(gca,result,diag);
nexttile; plotLateCollapse(gca,result,diag);
nexttile; plotMovingPositions(gca,result,diag);
exportgraphics(fig,fullfile(outDir,'Figure7_2D_constant_SLR.png'),'Resolution',300);
exportgraphics(fig,fullfile(outDir,'Figure7_2D_constant_SLR.pdf'),'ContentType','vector');

fprintf('Saved Figure 7 to %s\n',outDir);


function addPhaseBars(ax,tStages)
labels={'progradation','autoretreat','post-autobreak'}; xl=xlim(ax); yl=ylim(ax); yy=yl(1)+0.965*diff(yl); spans=[xl(1) tStages(1);tStages(1) tStages(3);tStages(3) xl(2)]; hold(ax,'on');
for k=1:3
 if spans(k,2)<=spans(k,1); continue; end
 plot(ax,spans(k,:),[yy yy],'k-','LineWidth',0.8,'HandleVisibility','off');
 text(ax,mean(spans(k,:)),yy+0.035*diff(yl),labels{k},'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8,'BackgroundColor','w','Margin',1,'Clipping','off');
end
end

function plotPhysicalTrajectories(ax,r,diag)
t=r.times; a=r.p.sea_level.rate; stages=diag.stage_indices;
plot(ax,t,r.center_abt,'LineWidth',1.8,'DisplayName','ABT'); hold(ax,'on');
plot(ax,t,r.center_shoreline,'LineWidth',1.8,'DisplayName','shoreline');
plot(ax,t,r.center_toe,'LineWidth',1.8,'DisplayName','toe');
ip=stages(3); tg=t(ip:end); plot(ax,tg,r.center_abt(ip)-a*(tg-t(ip)),'k--','LineWidth',1.3,'DisplayName','slope = -a');
cols=lines(3); for k=1:3; xline(ax,t(stages(k)),':','Color',cols(k,:),'LineWidth',1.2,'HandleVisibility','off'); end
grid(ax,'on'); xlabel(ax,'time, t'); ylabel(ax,'x position'); title(ax,'(a) Centerline physical trajectories'); legend(ax,'Location','southwest','FontSize',8); addPhaseBars(ax,t(stages));
end

function plotPhysicalPlanform(ax,r,diag)
stages=diag.stage_indices; names=diag.stage_names; cols=[0 0.447 0.741;0.85 0.325 0.098;0.83 0.66 0]; hold(ax,'on');
for k=1:3
 b=r.boundaries{stages(k)}; curves={b.abt,b.shoreline,b.toe}; styles={'-','--',':'};
 for m=1:3; valid=isfinite(curves{m}); plot(ax,curves{m}(valid),r.y(valid),'Color',cols(k,:),'LineStyle',styles{m},'LineWidth',1.8,'HandleVisibility','off'); end
end
h=gobjects(1,6); for k=1:3; h(k)=plot(ax,nan,nan,'Color',cols(k,:),'LineWidth',2); end
h(4)=plot(ax,nan,nan,'k-','LineWidth',1.6); h(5)=plot(ax,nan,nan,'k--','LineWidth',1.6); h(6)=plot(ax,nan,nan,'k:','LineWidth',1.6);
legend(ax,h,[names {'ABT','shoreline','toe'}],'Location','best','FontSize',8); grid(ax,'on'); axis(ax,'equal'); xlabel(ax,'x'); ylabel(ax,'y'); title(ax,'(b) Physical plan-view boundary evolution');
end

function plotLateCollapse(ax,r,diag)
a=r.p.sea_level.rate; t=r.times; late=diag.late_indices; cmap=parula(numel(late)); hold(ax,'on');
for n=1:numel(late)
 i=late(n); b=r.boundaries{i}; va=isfinite(b.abt); vs=isfinite(b.shoreline);
 plot(ax,b.abt(va)+a*t(i),r.y(va),'Color',cmap(n,:),'LineWidth',1.6);
 plot(ax,b.shoreline(vs)+a*t(i),r.y(vs),'Color',cmap(n,:),'LineWidth',1.6,'LineStyle','--');
end
h=gobjects(1,2+numel(late)); h(1)=plot(ax,nan,nan,'k-','LineWidth',1.6); h(2)=plot(ax,nan,nan,'k--','LineWidth',1.6); labs={'ABT','shoreline'};
for n=1:numel(late); h(2+n)=plot(ax,nan,nan,'Color',cmap(n,:),'LineWidth',1.6); labs{2+n}=sprintf('t=%.1f',t(late(n))); end %#ok<AGROW>
legend(ax,h,labs,'Location','best','FontSize',8); axis(ax,'equal'); grid(ax,'on'); xlabel(ax,'moving coordinate, \xi=x+at'); ylabel(ax,'y'); title(ax,'(c) Late-time planform collapse');
end

function plotMovingPositions(ax,r,diag)
a=r.p.sea_level.rate; t=r.times; stages=diag.stage_indices;
plot(ax,t,r.center_abt+a*t,'LineWidth',1.8,'DisplayName','ABT: r + at'); hold(ax,'on');
plot(ax,t,r.center_shoreline+a*t,'LineWidth',1.8,'DisplayName','shoreline: s + at');
plot(ax,t,r.center_toe,'LineWidth',1.8,'DisplayName','toe: physical x');
cols=lines(3); for k=1:3; xline(ax,t(stages(k)),':','Color',cols(k,:),'LineWidth',1.2,'HandleVisibility','off'); end
grid(ax,'on'); xlabel(ax,'time, t'); ylabel(ax,'position'); title(ax,'(d) Post-autobreak translation test'); legend(ax,'Location','southeast','FontSize',8); addPhaseBars(ax,t(stages));
end
