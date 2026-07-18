% make_Figure8_1D_cycles_finite_foreset.m
% Figure 8 using the shared geoenthalpy1d core model.
% No overall figure title is added; the manuscript caption provides the title.

clear; clc; close all;

% Repository path guard: use the shared core in this folder, not an older
% copy elsewhere on the MATLAB path.
clear classes;
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir,'-begin');
rehash;
corePath = which('geoenthalpy1d');
if isempty(corePath) || ~strcmpi(fileparts(corePath),scriptDir)
    error('This script must use %s from the same folder. MATLAB found: %s', 'geoenthalpy1d.m', corePath);
end
if ~strcmp(geoenthalpy1d.version(),'1.0.0')
    error('Unexpected geoenthalpy1d version: %s', geoenthalpy1d.version());
end

outDir = fullfile(fileparts(mfilename('fullpath')), 'output');
if ~exist(outDir, 'dir'); mkdir(outDir); end

% USER INPUTS -- direct nondimensional, beta-normalized values.
p = struct();
p.Rab = 0.26;
p.Ctop = 0.20;
p.Cfore = 2.60;
p.Dtop = 1.0;
p.Dfore = 1.0;
p.sea_level = struct('kind','sine_after','value0',0.0,'lambda_z',0.0,'a',0.0, ...
    'amplitude',1.10,'period',5.00,'start_time',3.00);

g = struct('x_min',-8.0,'x_max',8.0,'dx',0.025,'t_end',23.0,'cfl',0.25,'save_dt',0.025,'h_tol',1e-7);
layersPerCycle = 4;
nCycles = 4;

num = geoenthalpy1d.simulate(p,g);
diag = diagnoseCycleRun(p,g,num);
strat = buildPreservedStratigraphy(g,num,p.sea_level.period,p.sea_level.start_time,layersPerCycle);

fig = figure('Color','w','Position',[60 60 1500 1000]);
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
nexttile; plotBoundaryTrajectories(gca,p,num,diag);
nexttile; plotErosionDeposition(gca,p,num,diag);
nexttile; plotPreservedStratigraphy(gca,num,strat);
nexttile; plotSedimentPartition(gca,num,diag);

try
    exportgraphics(fig, fullfile(outDir,'Figure8_1D_cycles_finite_foreset.png'),'Resolution',300);
    exportgraphics(fig, fullfile(outDir,'Figure8_1D_cycles_finite_foreset.pdf'),'ContentType','vector');
catch
    saveas(fig, fullfile(outDir,'Figure8_1D_cycles_finite_foreset.png'));
end



function diag = diagnoseCycleRun(p,g,num) %#ok<INUSD>
 t = num.times; x = num.x;
 drdt = gradient(num.abt, t); dsdt = gradient(num.shoreline, t); dudt = gradient(num.toe, t);
 window = max(3, round(0.10 * p.sea_level.period / median(diff(t))));
 drdt = movmean(drdt, window, 'omitnan'); dsdt = movmean(dsdt, window, 'omitnan'); dudt = movmean(dudt, window, 'omitnan');
 velocityTol = 2e-3;
 diag.autoretreatMask = dsdt < -velocityTol & dudt > velocityTol;
 diag.separation = num.toe - num.shoreline;
 nt = numel(t); diag.Vtop = zeros(1,nt); diag.Vfore = zeros(1,nt);
 for k = 1:nt
   sNow = num.shoreline(k); if isnan(sNow), continue; end
   topMask = x <= sNow; foreMask = x >= sNow;
   if nnz(topMask)>1, diag.Vtop(k)=trapz(x(topMask), num.H(k,topMask)); end
   if nnz(foreMask)>1, diag.Vfore(k)=trapz(x(foreMask), num.H(k,foreMask)); end
 end
 diag.Vtotal = diag.Vtop + diag.Vfore;
 diag.foreFraction = diag.Vfore ./ max(diag.Vtotal, eps);
 dtOut = diff(t); diag.rateT = 0.5*(t(1:end-1)+t(2:end)); diag.dHdt = diff(num.H,1,1)./dtOut(:);
 diag.finalCycleStart = p.sea_level.start_time + 3 * p.sea_level.period; diag.finalCycleEnd = diag.finalCycleStart + p.sea_level.period;
 omega = 2*pi/p.sea_level.period; finalMask = diag.rateT>=diag.finalCycleStart & diag.rateT<=diag.finalCycleEnd; rising = cos(omega*(diag.rateT-p.sea_level.start_time))>0;
 diag.topsetErosionDuringRise = 0; diag.foresetReworkingFinalCycle = 0; dtSave = median(diff(t));
 for k = find(finalMask)
    topMask = num.H(k,:)>1e-6 & num.eta(k,:)>=num.Z(k) & x<=num.shoreline(k);
    foreMask = num.H(k,:)>1e-6 & x>=num.shoreline(k) & x<=num.toe(k)+0.1;
    if rising(k) && nnz(topMask)>1
      diag.topsetErosionDuringRise = diag.topsetErosionDuringRise + trapz(x(topMask), max(-diag.dHdt(k,topMask),0))*dtSave;
    end
    if nnz(foreMask)>1
      diag.foresetReworkingFinalCycle = diag.foresetReworkingFinalCycle + trapz(x(foreMask), max(-diag.dHdt(k,foreMask),0))*dtSave;
    end
 end
end

function strat = buildPreservedStratigraphy(g,num,period,tSpin,layersPerCycle)
 layerDt = period / layersPerCycle; layerTimes = tSpin:layerDt:g.t_end; nLayers = numel(layerTimes); nx = numel(num.x);
 surfaces = nan(nLayers,nx); idx = zeros(1,nLayers);
 for j = 1:nLayers
   [~,idx(j)] = min(abs(num.times-layerTimes(j)));
   surfaces(j,:) = num.eta(idx(j),:);
   for k = idx(j)+1:numel(num.times)
      surfaces(j,:) = min(surfaces(j,:), num.eta(k,:));
   end
   surfaces(j,:) = max(surfaces(j,:), num.E);
 end
 for j = 2:nLayers
   surfaces(j,:) = max(surfaces(j,:), surfaces(j-1,:));
 end
 strat.times = layerTimes; strat.idx = idx; strat.surfaces = surfaces;
end

function plotBoundaryTrajectories(ax,p,num,diag)
 hold(ax,'on');
 allData = [num.abt,num.shoreline,num.toe,num.Z]; finite = isfinite(allData); yl=[min(allData(finite))-0.35, max(allData(finite))+0.35]; ylim(ax,yl);
 shadeMaskIntervals(ax,num.times,diag.autoretreatMask,yl,[0.93 0.88 0.75],0.45);
 plot(ax,num.times,num.abt,'LineWidth',1.9,'DisplayName','ABT');
 plot(ax,num.times,num.shoreline,'LineWidth',1.9,'DisplayName','shoreline');
 plot(ax,num.times,num.toe,'LineWidth',1.9,'DisplayName','toe');
 plot(ax,num.times,num.Z,'k--','LineWidth',1.25,'DisplayName','sea level');
 xline(ax,p.sea_level.start_time,':','HandleVisibility','off','Color',[0.5 0.5 0.5]);
 text(ax,p.sea_level.start_time+0.06,yl(2)-0.12*diff(yl),'cycle forcing begins','Rotation',90,'VerticalAlignment','top','HorizontalAlignment','left','FontSize',8,'Color',[0.35 0.35 0.35],'BackgroundColor','w');
 text(ax,num.times(end)-0.30*(num.times(end)-num.times(1)),yl(1)+0.08*diff(yl),'shaded: shoreline retreats while toe progrades','FontSize',8,'BackgroundColor','w','Margin',1);
 xlabel(ax,'time, t'); ylabel(ax,'position or elevation'); grid(ax,'on'); legend(ax,'Location','northwest'); title(ax,'(a) Sea-level forcing and moving-boundary trajectories','FontWeight','bold');
end

function plotErosionDeposition(ax,p,num,diag)
 tMask = diag.rateT>=diag.finalCycleStart & diag.rateT<=diag.finalCycleEnd; timeMask = num.times>=diag.finalCycleStart & num.times<=diag.finalCycleEnd;
 xLower = min(num.abt(timeMask),[],'omitnan')-0.55; xUpper = max(num.toe(timeMask),[],'omitnan')+0.55; xMask = num.x>=xLower & num.x<=xUpper;
 data = diag.dHdt(tMask,xMask); finiteVals = abs(data(isfinite(data))); if isempty(finiteVals), clim=1; else, clim=max(prctile(finiteVals,98),1e-6); end
 imagesc(ax, num.x(xMask), diag.rateT(tMask), data); set(ax,'YDir','normal'); colormap(ax, bluewhitered(256)); caxis(ax,[-clim clim]); cb=colorbar(ax); cb.Label.String='\partial H/\partial t';
 hold(ax,'on'); plot(ax,num.abt(timeMask),num.times(timeMask),'k-','LineWidth',1.2,'DisplayName','ABT'); plot(ax,num.shoreline(timeMask),num.times(timeMask),'k--','LineWidth',1.2,'DisplayName','shoreline'); plot(ax,num.toe(timeMask),num.times(timeMask),'k:','LineWidth',1.5,'DisplayName','toe');
 riseIntervals = [diag.finalCycleStart, diag.finalCycleStart+0.25*p.sea_level.period; diag.finalCycleStart+0.75*p.sea_level.period, diag.finalCycleEnd]; yl=ylim(ax);
 for ii=1:size(riseIntervals,1)
   y1=riseIntervals(ii,1); y2=riseIntervals(ii,2); patch(ax,[xLower xUpper xUpper xLower],[y1 y1 y2 y2],[0.9 0.9 0.9],'FaceAlpha',0.20,'EdgeColor','none','HandleVisibility','off');
   text(ax,xUpper-0.04*(xUpper-xLower),0.5*(y1+y2),'SL rising','Rotation',90,'HorizontalAlignment','right','VerticalAlignment','middle','FontSize',8,'BackgroundColor','w','Margin',1);
 end
 text(ax,xLower+0.03*(xUpper-xLower),yl(2)-0.05*diff(yl),sprintf('red: deposition\nblue: erosion'),'FontSize',8,'VerticalAlignment','top','BackgroundColor','w','Margin',1);
 xlabel(ax,'distance, x'); ylabel(ax,'time, t'); legend(ax,'Location','southwest'); title(ax,'(b) Erosion and deposition during final cycle','FontWeight','bold');
end

function plotPreservedStratigraphy(ax,num,strat)
 hold(ax,'on'); x=num.x; bed=num.E; finalSurface=num.eta(end,:); surfaces=strat.surfaces; nLayers=size(surfaces,1); cols=parula(nLayers+1); lower=bed;
 for j=1:nLayers
   upper=surfaces(j,:); fill(ax,[x fliplr(x)],[lower fliplr(upper)],cols(j,:),'EdgeColor','none','HandleVisibility','off'); lower=upper; end
 fill(ax,[x fliplr(x)],[lower fliplr(finalSurface)],cols(end,:),'EdgeColor','none','HandleVisibility','off');
 plot(ax,x,bed,'k-','LineWidth',1.0); plot(ax,x,finalSurface,'k-','LineWidth',1.2);
 xLimits=[num.abt(end)-1.0, num.toe(end)+1.0]; xlim(ax,xLimits); xMask=x>=xLimits(1)&x<=xLimits(2); yCollect=[bed(xMask), finalSurface(xMask)]; yMin=min(yCollect,[],'omitnan'); yMax=max(yCollect,[],'omitnan'); ylim(ax,[yMin-0.35,yMax+0.35]);
 text(ax,xLimits(1)+0.03*diff(xLimits),yMax-0.05*(yMax-yMin),sprintf('%d quarter-cycle surfaces',nLayers),'FontSize',8,'BackgroundColor','w','Margin',1);
 xlabel(ax,'distance, x'); ylabel(ax,'elevation, h'); title(ax,'(c) Preserved stratigraphic architecture','FontWeight','bold');
end

function plotSedimentPartition(ax,num,diag)
 yyaxis(ax,'left'); plot(ax,num.times,diag.Vtop,'LineWidth',1.8,'DisplayName','topset storage'); hold(ax,'on'); plot(ax,num.times,diag.Vfore,'--','LineWidth',1.8,'DisplayName','foreset storage'); ylabel(ax,'sediment volume'); xlabel(ax,'time, t'); grid(ax,'on');
 yyaxis(ax,'right'); plot(ax,num.times,diag.foreFraction,'k--','LineWidth',1.25,'DisplayName','foreset fraction'); ylabel(ax,'foreset fraction'); ylim(ax,[0 1]);
 legend(ax,'Location','northwest'); title(ax,'(d) Topset and foreset sediment storage','FontWeight','bold');
end

function shadeMaskIntervals(ax,t,mask,yl,color,alphaValue)
 if ~any(mask), return; end
 transitions = diff([false, mask, false]); iStart = find(transitions==1); iEnd = find(transitions==-1)-1;
 for k = 1:numel(iStart)
   x1=t(iStart(k)); x2=t(iEnd(k)); patch(ax,[x1 x2 x2 x1],[yl(1) yl(1) yl(2) yl(2)],color,'FaceAlpha',alphaValue,'EdgeColor','none','HandleVisibility','off');
 end
end

function cmap = bluewhitered(n)
 if nargin<1, n=256; end
 n1=floor(n/2); n2=n-n1; blue=[linspace(0.05,1,n1)',linspace(0.20,1,n1)',ones(n1,1)]; red=[ones(n2,1),linspace(1,0.05,n2)',linspace(1,0.02,n2)']; cmap=[blue; red];
end
