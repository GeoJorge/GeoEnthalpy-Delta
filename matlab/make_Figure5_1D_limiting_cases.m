% make_Figure5_1D_limiting_cases.m
% Each numerical and analytical case is solved once and reused by both panels.
% If an analytical branch is unavailable, the numerical result still plots.

clear; close all; clc; clear classes;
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
% USER INPUTS -- all values are nondimensional and beta-normalized
% =========================================================================
Rab=0.20; Ctop=0.00; CforeLarge=200.0; Rnu=1.0;
lambdaRise=0.10;
lambdaGrad=-0.5*sqrt(2*Rab^3/(1-Rab));
profileTimes=[0.35 1.00 2.00]; tEnd=2.00;
manuscriptResolution=true;
if manuscriptResolution; dx=0.006; else; dx=0.010; end
cfl=0.25; saveDt=0.02; hTol=1e-8;
case1=makeCase('vertical-foreset limit',Rab,Ctop,CforeLarge,lambdaRise,Rnu,[0.30;0.10;0.105],[0.15;0.20],false);
case2=makeCase('graded-river limit',Rab,Ctop,CforeLarge,lambdaGrad,Rnu,[0.02;0.35;0.351],[0.0;0.35],true);
% =========================================================================

prep1=prepareCase(case1,profileTimes,tEnd,dx,cfl,saveDt,hTol);
prep2=prepareCase(case2,profileTimes,tEnd,dx,cfl,saveDt,hTol);

fig=figure('Color','w','Position',[80 80 1250 900]);
tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
plotTrajectory(nexttile,prep1); title('(a) Vertical-foreset limit, square-root sea-level rise','FontWeight','normal');
plotProfiles(nexttile,prep1,profileTimes); title('(b) Profile evolution, vertical-foreset limit','FontWeight','normal');
plotTrajectory(nexttile,prep2); title('(c) Graded-river limit, square-root sea-level fall','FontWeight','normal');
plotProfiles(nexttile,prep2,profileTimes); title('(d) Profile evolution, graded-river limit','FontWeight','normal');
title(tl,' '); % Overall title omitted; supplied by manuscript caption.

try
 exportgraphics(fig,fullfile(outDir,'Figure5_1D_3MB_limiting_cases.png'),'Resolution',300);
 exportgraphics(fig,fullfile(outDir,'Figure5_1D_3MB_limiting_cases.pdf'),'ContentType','vector');
catch
 saveas(fig,fullfile(outDir,'Figure5_1D_3MB_limiting_cases.png'));
end
fprintf('Saved Figure 5 to %s\n',outDir);

function c=makeCase(name,Rab,Ctop,Cfore,lambdaZ,Rnu,guess3,guess2,useGraded)
c=struct('name',name,'Rab',Rab,'Ctop',Ctop,'Cfore',Cfore,'lambdaZ',lambdaZ, ...
 'Rnu',Rnu,'guess3',guess3,'guess2',guess2,'useGraded',useGraded);
end

function prep=prepareCase(c,profileTimes,tEnd,dx,cfl,saveDt,hTol)
p=struct('Rab',c.Rab,'Ctop',c.Ctop,'Cfore',c.Cfore,'Dtop',1,'Dfore',c.Rnu, ...
 'sea_kind','sqrt','lambda_z',c.lambdaZ,'Z0',0);
g=struct('x_min',-7,'x_max',8,'dx',dx,'t_end',tEnd,'cfl',cfl,'save_dt',saveDt,'h_tol',hTol);
saveTimes=unique([0:saveDt:tEnd profileTimes]);
num=geoenthalpy1d.simulate(p,g,saveTimes);
[sol3,ok3,msg3]=geoenthalpy1d.trySolve3MB(c.Rab,c.Ctop,c.Cfore,c.lambdaZ,c.Rnu,c.guess3);
if ~ok3; warning('%s: %s',c.name,msg3); end
try
 if c.useGraded
   if ~(c.Rab>0 && c.Rab<1); error('The graded-river solution requires 0<R_ab<1.'); end
   sol2=geoenthalpy1d.gradedVerticalSolution(c.Rab);
 else
   sol2=geoenthalpy1d.solveVerticalForeset(c.Rab,c.lambdaZ,c.guess2);
 end
 ok2=true; msg2='Limiting analytical solution available.';
catch ME
 sol2=struct(); ok2=false; msg2=ME.message; warning('%s: %s',c.name,msg2);
end
prep=struct('c',c,'p',p,'g',g,'num',num,'sol3',sol3,'ok3',ok3,'msg3',msg3, ...
 'sol2',sol2,'ok2',ok2,'msg2',msg2);
end

function noteUnavailable(ax,txt,y)
if nargin<3; y=0.97; end
text(ax,0.03,y,txt,'Units','normalized','VerticalAlignment','top','FontSize',8, ...
 'BackgroundColor','w','EdgeColor',[0.65 0.65 0.65],'Margin',3);
end

function plotTrajectory(ax,p)
num=p.num; cols=[0 0.447 0.741;0.850 0.325 0.098;0 0.620 0.450]; hold(ax,'on');
if p.ok3
 [r3,s3,u3]=geoenthalpy1d.trajectories3MB(p.sol3,num.times);
 plot(ax,num.times,r3,'Color',cols(1,:),'LineWidth',2);
 plot(ax,num.times,s3,'Color',cols(2,:),'LineWidth',2);
 plot(ax,num.times,u3,'Color',cols(3,:),'LineWidth',2);
else
 noteUnavailable(ax,'3MB branch unavailable; numerical solution shown',0.97);
end
skip=max(1,round(numel(num.times)/35)); ii=1:skip:numel(num.times);
plot(ax,num.times(ii),num.abt(ii),'o','Color',cols(1,:),'MarkerSize',4.2);
plot(ax,num.times(ii),num.shoreline(ii),'o','Color',cols(2,:),'MarkerSize',4.2);
plot(ax,num.times(ii),num.toe(ii),'o','Color',cols(3,:),'MarkerSize',4.2);
if p.ok2
 [r2,s2]=geoenthalpy1d.trajectoriesVertical(p.sol2,num.times);
 plot(ax,num.times,r2,'k--','LineWidth',1.5); plot(ax,num.times,s2,'k-.','LineWidth',1.5);
else
 noteUnavailable(ax,'limiting branch unavailable',0.82);
end
yline(ax,0,'Color',[0.78 0.78 0.78]); xlabel(ax,'time, t'); ylabel(ax,'boundary position'); grid(ax,'on');
end

function plotProfiles(ax,p,profileTimes)
num=p.num; cols=[0 0.447 0.741;0.850 0.325 0.098;0 0.620 0.450]; hold(ax,'on');
for j=1:numel(profileTimes)
 [~,k]=min(abs(num.times-profileTimes(j))); t=num.times(k); col=cols(j,:);
 idx=find(num.x>=-0.55 & num.x<=1.55); idx=idx(1:6:end);
 plot(ax,num.x(idx),num.eta(k,idx),'o','Color',col,'MarkerSize',3);
 if p.ok3
   [x3,h3]=geoenthalpy1d.profile3MB(p.sol3,t,700); plot(ax,x3,h3,'Color',col,'LineWidth',1.8);
 end
 if p.ok2
   [xv,hv,xvv,hvv]=geoenthalpy1d.profileVertical(p.sol2,t,700);
   plot(ax,xv,hv,'k--','LineWidth',1); plot(ax,xvv,hvv,'k--','LineWidth',1);
 end
end
xx=linspace(-0.55,1.55,300); plot(ax,xx,-xx,'Color',[0.45 0.45 0.45],'LineWidth',1.1);
yline(ax,geoenthalpy1d.seaLevel(p.p,profileTimes(end)),':','Color',[0.2 0.2 0.2]);
xlim(ax,[-0.55 1.55]); ylim(ax,[-1.55 0.55]); xlabel(ax,'distance, x'); ylabel(ax,'elevation, eta'); grid(ax,'on');
if ~p.ok3; noteUnavailable(ax,'3MB profile unavailable; numerical and limiting profiles shown',0.97); end
end
