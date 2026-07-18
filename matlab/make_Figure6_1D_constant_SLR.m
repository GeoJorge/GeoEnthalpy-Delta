% make_Figure6_1D_constant_SLR.m
% All inputs below are direct nondimensional, beta-normalized values.
% Numerical simulations always run. Appendix-B analytical curves are added
% only when Ctop + Rab/Dtop < 1 and the other active-topset conditions hold.

clear; clc; close all; clear classes;
scriptDir=fileparts(mfilename('fullpath')); addpath(scriptDir,'-begin'); rehash;
corePath=which('geoenthalpy1d');
if isempty(corePath) || ~strcmpi(fileparts(corePath),scriptDir)
    error('This script must use geoenthalpy1d.m from the same folder. MATLAB found: %s',corePath);
end
if ~strcmp(geoenthalpy1d.version(),'1.0.0')
    error('Unexpected geoenthalpy1d version: %s',geoenthalpy1d.version());
end
outDir=fullfile(scriptDir,'output'); if ~exist(outDir,'dir'); mkdir(outDir); end

% =========================================================================
% USER INPUTS
% =========================================================================
Rab=0.6045454545; aSLR=0.2272727273; Cfore=4.0909090909;
Dtop=1.0; Dfore=1.0;
CtopLow=0.0227272727; CtopRef=0.0772727273; CtopHigh=0.1590909091;
xMin=-15; xMax=5; dx=0.05; tEnd=40; saveDt=0.10; cfl=0.40; hTol=1e-7;
panelAEnd=12; analyticalStart=30;
% =========================================================================

cases={makeCase('low','Lower topset threshold',CtopLow,'s'), ...
       makeCase('ref','Reference',CtopRef,'o'), ...
       makeCase('high','Higher topset threshold',CtopHigh,'^')};
g=struct('x_min',xMin,'x_max',xMax,'dx',dx,'t_end',tEnd,'cfl',cfl,'save_dt',saveDt,'h_tol',hTol);
results=cell(size(cases));
for k=1:numel(cases)
 p=makeParams(cases{k},Rab,Cfore,Dtop,Dfore,aSLR);
 r=geoenthalpy1d.simulate(p,g,[]); r.params=p; r.grid=g; results{k}=r;
end
ref=results{2};

fig=figure('Color','w','Position',[60 60 1250 790]);
tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
plotReferenceStratigraphy(nexttile(tl,[1 2]),ref,panelAEnd);
plotReferenceTrajectories(nexttile(tl,3),ref,analyticalStart);
plotThresholdSensitivity(nexttile(tl,4),cases,results,Rab,aSLR,Dtop,analyticalStart);
title(tl,' '); % Overall title omitted; supplied by manuscript caption.
try
 exportgraphics(fig,fullfile(outDir,'Figure6_1D_constant_SLR.png'),'Resolution',300);
 exportgraphics(fig,fullfile(outDir,'Figure6_1D_constant_SLR.pdf'),'ContentType','vector');
catch
 saveas(fig,fullfile(outDir,'Figure6_1D_constant_SLR.png'));
end
fprintf('Saved Figure 6 to %s\n',outDir);

function c=makeCase(key,name,Ctop,marker)
c=struct('key',key,'name',name,'Ctop',Ctop,'marker',marker);
end
function p=makeParams(c,Rab,Cfore,Dtop,Dfore,a)
p=struct('Rab',Rab,'Ctop',c.Ctop,'Cfore',Cfore,'Dtop',Dtop,'Dfore',Dfore,'sea_kind','linear','a',a,'Z0',0);
end
function idx=nearestIndex(t,target); [~,idx]=min(abs(t-target)); end
function [tSR,tToe,iSR,iToe,finalToe]=detectTransitions(r,tolCells)
if nargin<2; tolCells=0.5; end
[~,iSR]=max(r.shoreline); tailN=max(5,round(numel(r.times)/10));
finalToe=median(r.toe(end-tailN+1:end),'omitnan'); tol=tolCells*r.grid.dx; iToe=numel(r.times);
for ii=iSR+1:numel(r.times)
 if max(abs(r.toe(ii:end)-finalToe),[],'omitnan')<=tol; iToe=ii; break; end
end
tSR=r.times(iSR); tToe=r.times(iToe);
end
function plotReferenceStratigraphy(ax,r,tShow)
hold(ax,'on'); x=r.x; E=r.E; times=r.times; H=r.H; eta=r.eta; Z=r.Z; g=r.grid;
iShow=nearestIndex(times,tShow); [~,tToe]=detectTransitions(r,0.5);
active=H(iShow,:)>5*g.h_tol;
patch(ax,[x(active) fliplr(x(active))],[E(active) fliplr(eta(iShow,active))],[0.92 0.85 0.68],'EdgeColor','none','FaceAlpha',0.4);
stride=max(1,round(0.45/g.save_dt));
for k=1:stride:iShow
 m=H(k,:)>max(1e-5,50*g.h_tol); if nnz(m)>3; plot(ax,x(m),eta(k,m),'Color',[0.6 0.6 0.6],'LineWidth',0.65); end
end
m=times<=tShow; plot(ax,r.shoreline(m),Z(m),'Color',[0.850 0.325 0.098],'LineWidth',2.6); plot(ax,x,E,'k--','LineWidth',1.1);
k2=nearestIndex(times,0.5*(tToe+tShow)); text(ax,r.shoreline(k2)+0.55,Z(k2)+0.45,'SH trajectory','FontSize',9);
xlim(ax,[-6.1 2.4]); ylim(ax,[-2.05 4]); xlabel(ax,'down-system distance, x'); ylabel(ax,'elevation, eta'); grid(ax,'on');
title(ax,'(a) Reference prism evolution and shoreline trajectory','FontWeight','normal');
end
function plotReferenceTrajectories(ax,r,analyticStart)
hold(ax,'on'); t=r.times; p=r.params; sample=max(1,round(0.75/r.grid.save_dt)); ii=1:sample:numel(t);
cols=[0 0.447 0.741;0.850 0.325 0.098;0 0.620 0.450];
plot(ax,t(ii),r.abt(ii),'o','MarkerFaceColor','w','Color',cols(1,:)); plot(ax,t(ii),r.shoreline(ii),'o','MarkerFaceColor','w','Color',cols(2,:)); plot(ax,t(ii),r.toe(ii),'o','MarkerFaceColor','w','Color',cols(3,:));
[sol,ok,msg]=geoenthalpy1d.tryPostAutobreakSolution(p.Rab,p.Ctop,p.a,p.Dtop); [~,~,~,~,toeConst]=detectTransitions(r,0.5);
if ok
 [ra,sa]=geoenthalpy1d.trajectoriesPostAutobreak(sol,t); m=t>=analyticStart;
 plot(ax,t(m),ra(m),'Color',cols(1,:),'LineWidth',2); plot(ax,t(m),sa(m),'Color',cols(2,:),'LineWidth',2); plot(ax,t(m),toeConst+zeros(size(t(m))),'Color',cols(3,:),'LineWidth',2);
 xline(ax,analyticStart,':','Color',[0.6 0.6 0.6]);
else
 warning('Figure 6 reference: %s',msg); text(ax,0.03,0.96,'analytical branch unavailable; numerical solution shown','Units','normalized','VerticalAlignment','top','BackgroundColor','w','EdgeColor',[0.6 0.6 0.6]);
end
xlabel(ax,'time, t'); ylabel(ax,'boundary position, x'); xlim(ax,[0 t(end)]); grid(ax,'on'); title(ax,'(b) Reference boundary trajectories','FontWeight','normal');
end
function plotThresholdSensitivity(ax,cases,results,Rab,a,Dtop,analyticStart)
hold(ax,'on'); cmin=0.8*min(cellfun(@(c)c.Ctop,cases)); cmax=1.1*max(cellfun(@(c)c.Ctop,cases)); cvals=linspace(cmin,cmax,200); rstar=nan(size(cvals)); sstar=rstar;
for i=1:numel(cvals)
 [sol,ok]=geoenthalpy1d.tryPostAutobreakSolution(Rab,cvals(i),a,Dtop); if ok; rstar(i)=sol.r_star; sstar(i)=sol.s_star; end
end
plot(ax,cvals,rstar,'Color',[0 0.447 0.741],'LineWidth',2); plot(ax,cvals,sstar,'Color',[0.850 0.325 0.098],'LineWidth',2);
for k=1:numel(cases)
 r=results{k}; late=r.times>=analyticStart; xiR=median(r.abt(late)+a*r.times(late),'omitnan'); xiS=median(r.shoreline(late)+a*r.times(late),'omitnan');
 plot(ax,cases{k}.Ctop,xiR,cases{k}.marker,'Color',[0 0.447 0.741],'MarkerFaceColor','w','MarkerSize',7); plot(ax,cases{k}.Ctop,xiS,cases{k}.marker,'Color',[0.850 0.325 0.098],'MarkerFaceColor','w','MarkerSize',7);
end
xlabel(ax,'topset threshold, C_{top}^x'); ylabel(ax,'late-time moving coordinate, xi=x+at'); grid(ax,'on'); title(ax,'(c) Topset-threshold sensitivity in moving coordinates','FontWeight','normal');
legend(ax,{'ABT analytical where available','SH analytical where available','numerical cases'},'Location','best');
end
