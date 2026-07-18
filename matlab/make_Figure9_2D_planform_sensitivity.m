% make_Figure9_2D_planform_sensitivity.m
% Figure 9 using the shared geoenthalpy2d core and centralized diagnostics.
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
targetVolume=3.8181818182;
g=struct('x_min',-5,'x_max',5,'y_min',-3.2,'y_max',3.2,'dx',0.080,'dy',0.080,'target_volume',targetVolume,'cfl',0.40,'save_dt',0.10,'h_tol',1e-7);
base=baseParams(); cases=cell(1,8);
cases{1}=setCase(base,'low lateral thresholds','Ctop_y',0.1363636364,'Cfore_y',2.0454545455);
cases{2}=setCase(base,'high lateral thresholds','Ctop_y',0.7272727273,'Cfore_y',5.4545454545);
cases{3}=setCase(base,'low down-system foreset threshold','Cfore_x',2.0454545455);
cases{4}=setCase(base,'high down-system foreset threshold','Cfore_x',5.4545454545);
cases{5}=setCase(base,'low sediment supply','Qin',0.3636363636);
cases{6}=setCase(base,'high sediment supply','Qin',0.8181818182);
cases{7}=setCase(base,'narrow feeder','feeder_width',0.80);
cases{8}=setCase(base,'wide feeder','feeder_width',1.60);
titles={'(a) Low lateral thresholds','(b) High lateral thresholds','(c) Low down-system foreset threshold','(d) High down-system foreset threshold','(e) Low sediment supply','(f) High sediment supply','(g) Narrow feeder','(h) Wide feeder'};
results=cell(1,8); vmax=0;
for k=1:8
 fprintf('[%d/8] Running %s ...\n',k,cases{k}.name); results{k}=geoenthalpy2d.simulate(cases{k},g,false); vmax=max(vmax,max(results{k}.H,[],'all'));
end
fig=figure('Color','w','Position',[60 30 1250 1500]); tiledlayout(fig,4,2,'TileSpacing','compact','Padding','compact');
for k=1:8; ax=nexttile; plotCase(ax,results{k},titles{k},vmax); end
cb=colorbar(nexttile(8)); cb.Layout.Tile='east'; cb.Label.String='sediment thickness, H';
hold(nexttile(8),'on'); h1=plot(nan,nan,'Color',[0 0.447 0.741],'LineWidth',2.2); h2=plot(nan,nan,'Color',[0.85 0.325 0.098],'LineWidth',2.2); h3=plot(nan,nan,'Color',[0 0.62 0.45],'LineWidth',2.2); h4=plot(nan,nan,'k-','LineWidth',4.8);
lg=legend([h1 h2 h3 h4],{'ABT','shoreline','toe','feeder'},'Orientation','horizontal','Location','southoutside'); lg.Layout.Tile='south';
exportgraphics(fig,fullfile(outDir,'Figure9_2D_planform_sensitivity.png'),'Resolution',300); exportgraphics(fig,fullfile(outDir,'Figure9_2D_planform_sensitivity.pdf'),'ContentType','vector');

function p=baseParams()
p.name='baseline'; p.Qin=0.6363636364; p.feeder_width=1.05; p.Ctop_x=0.0772727273; p.Ctop_y=0.3863636364; p.Cfore_x=4.0909090909; p.Cfore_y=4.0909090909; p.Dtop_x=1; p.Dtop_y=1; p.Dfore_x=1; p.Dfore_y=1; p.sea_level=struct('kind','fixed','value0',0,'rate',0);
end
function p=setCase(base,name,varargin); p=base; p.name=name; for ii=1:2:numel(varargin); p.(varargin{ii})=varargin{ii+1}; end; end
function plotCase(ax,r,titleText,vmax)
Hplot=r.H; Hplot(Hplot<=max(r.g.h_tol,0.01*vmax))=NaN; pcolor(ax,r.x,r.y,Hplot'); shading(ax,'flat'); colormap(ax,parula(256)); set(ax,'Color','w'); clim(ax,[0 vmax]); hold(ax,'on'); b=r.boundaries{end}; cols=[0 0.447 0.741;0.85 0.325 0.098;0 0.62 0.45];
valid=isfinite(b.abt); plot(ax,b.abt(valid),r.y(valid),'Color',cols(1,:),'LineWidth',2.2); valid=isfinite(b.shoreline); plot(ax,b.shoreline(valid),r.y(valid),'Color',cols(2,:),'LineWidth',2.2); valid=isfinite(b.toe); plot(ax,b.toe(valid),r.y(valid),'Color',cols(3,:),'LineWidth',2.2);
plot(ax,[r.x(1) r.x(1)],[-0.5*r.p.feeder_width 0.5*r.p.feeder_width],'k-','LineWidth',4.8); yline(ax,0,':','Color',[0.8 0.8 0.8]); title(ax,titleText); xlabel(ax,'down-system distance, x'); ylabel(ax,'cross-system distance, y'); axis(ax,'equal'); xlim(ax,[r.g.x_min r.g.x_max]); ylim(ax,[r.g.y_min r.g.y_max]);
end
