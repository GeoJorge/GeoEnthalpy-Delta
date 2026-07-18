% voller_minimal_fixed_grid_demo.m
%
% Minimal fixed-grid delta example adapted from a pedagogical script
% proposed by Vaughan R. Voller.
%
% PURPOSE
% -------
% This example exposes the essential fixed-grid idea with as little
% bookkeeping as possible:
%
%   1. evolve sediment thickness H on a stationary grid;
%   2. reconstruct the surface eta = E + H;
%   3. choose a topset or foreset critical slope from the donor-cell
%      elevation relative to sea level; and
%   4. allow depositional fronts to emerge from the evolving H field.
%
% The parameter values, stopping rule, and the two primary plotted outputs
% reproduce the numerical experiment in Simple_Main_VV_original.m.  The
% calculations are written more explicitly (including dx in the slope and
% conservative update) and include comments, safeguards, and optional
% general ABT/shoreline/toe diagnostics.
%
% IMPORTANT SCOPE
% ---------------
% This is a teaching example, not the implementation used to generate the
% manuscript figures.  The full beta-normalized model, availability limiter,
% analytical solutions, and publication diagnostics are in:
%
%       ../../matlab/geoenthalpy1d.m
%
% The original script tracks the first time successive offshore cells exceed
% H = 0.5.  That quantity is retained here as the "H=0.5 front-arrival
% proxy" so that Figure 2 matches the original calculation.  It is not a
% general shoreline definition: the actual shoreline is eta = Z, the ABT is
% the landward H = Htol crossing, and the toe is the seaward H = Htol
% crossing.  Set SHOW_GENERAL_BOUNDARIES = true to produce an optional third
% figure with those general diagnostics.
%
% Attribution: conceptual example proposed by Vaughan R. Voller and adapted
% for the GeoEnthalpy-Delta repository by Jorge Lorenzo-Trueba.

clear; close all; clc;

%% User-editable parameters used in the original example
q0 = 0.95;                 % imposed sediment input per unit width
K  = 1.0;                  % transport coefficient

% Critical slopes.  The bare subaerial basement has unit down-system slope.
% Choosing Ctop = 1-q0 makes the transport capacity of that bare surface
% equal to q0, so sediment can bypass it without initially accumulating.
Ctop  = 1.0 - q0;
Cfore = 4.0;

n  = 200;                  % number of cell centers
dx = 1.0;                  % uniform cell width
x  = (0.5:dx:n-0.5)';      % cell-center coordinates
dt = 0.1;                  % explicit time step
Z  = 0.0;                  % fixed sea level

% Planar basement.  It intersects sea level at x = 150.
E = 150.0 - x;

% Stop when the finite-thickness deposit reaches the first cell.
upstreamStopThickness = 0.01;

% Preserve Vaughan's front-arrival proxy: record when successive cells
% seaward of x=150 first exceed this sediment thickness.
frontThickness = 0.5;
targetCell = 151;

% Optional general moving-boundary diagnostics.  False preserves the two
% primary figures of the original example.  True adds a third figure.
SHOW_GENERAL_BOUNDARIES = false;
diagnosticEvery = 10;      % time-step interval for optional diagnostics
Htol = 1.0e-8;
maxSteps = 2.0e6;          % safeguard against an unintended infinite loop

%% Initialize the fixed-grid state
H = zeros(n,1);            % sediment thickness above basement
Hnew = H;
step = 0;

% Preallocate the original H=0.5 front-arrival record.
maxFrontRecords = n - targetCell + 1;
frontPosition = nan(maxFrontRecords,1);
frontTime = nan(maxFrontRecords,1);
nFront = 0;

% Optional diagnostic histories.
if SHOW_GENERAL_BOUNDARIES
    maxDiagnosticRecords = ceil(maxSteps/diagnosticEvery) + 1;
    diagnosticTime = nan(maxDiagnosticRecords,1);
    abtPosition = nan(maxDiagnosticRecords,1);
    shorelinePosition = nan(maxDiagnosticRecords,1);
    toePosition = nan(maxDiagnosticRecords,1);
    nDiagnostic = 0;
end

%% Explicit conservative time integration
while H(1) < upstreamStopThickness
    step = step + 1;
    if step > maxSteps
        error(['Maximum step count exceeded. Check the time step, stopping ', ...
               'condition, and transport parameters.']);
    end

    eta = E + H;
    Hnew(:) = H;

    % Imposed flux entering the first cell through the upstream face.
    qin = q0;

    % Sweep from upstream to downstream.  The outgoing flux from one cell is
    % the incoming flux to the next, which makes the update conservative.
    for i = 1:n-1
        if eta(i) >= Z
            C = Ctop;
        else
            C = Cfore;
        end

        % Positive slope points down-system.  Because dx=1 in the original
        % example, this is numerically identical to Vaughan's expression.
        slope = (eta(i) - eta(i+1))/dx;
        qout = K*max(slope - C, 0.0);

        Hnew(i) = H(i) + (dt/dx)*(qin - qout);
        qin = qout;
    end

    % The final cell is intentionally left unchanged.  The run terminates
    % before sediment interacts with the downstream boundary.
    H = Hnew;

    % Reproduce the front-arrival proxy in the original code.  Positions are
    % reported relative to the initial sea-level intersection at x=150.
    if targetCell <= n && H(targetCell) > frontThickness
        nFront = nFront + 1;
        frontPosition(nFront) = x(targetCell) - 150.0;
        frontTime(nFront) = step*dt;
        targetCell = targetCell + 1;
    end

    % Optional physically general boundary extraction.  This does not alter
    % the time integration or either of the original plotted outputs.
    if SHOW_GENERAL_BOUNDARIES && mod(step,diagnosticEvery) == 0
        nDiagnostic = nDiagnostic + 1;
        eta = E + H;
        [abtPosition(nDiagnostic), shorelinePosition(nDiagnostic), ...
            toePosition(nDiagnostic)] = diagnoseBoundaries(x,H,eta,Z,Htol);
        diagnosticTime(nDiagnostic) = step*dt;
    end
end

frontPosition = frontPosition(1:nFront);
frontTime = frontTime(1:nFront);
eta = E + H;

%% Figure 1: final surface, sea level, basement, and initial shoreline datum
figure(1); clf;
plot(x,eta,'LineWidth',1.5,'DisplayName','final surface, E+H');
hold on;
plot([0 200],[Z Z],'LineWidth',1.1,'DisplayName','sea level');
plot([0 200],[150 -50],'LineWidth',1.1,'DisplayName','basement');
plot([150 150],[-50 150],'k:','LineWidth',1.0, ...
    'DisplayName','initial sea-level intersection');
xlabel('distance, x');
ylabel('elevation');
title('Final fixed-grid sedimentary profile');
grid on;
legend('Location','best');

%% Figure 2: original H=0.5 front-arrival proxy
figure(2); clf;
plot(frontTime,frontPosition,'LineWidth',1.5);
xlabel('time');
ylabel('distance seaward of x=150');
title('Arrival of the H=0.5 thickness threshold');
grid on;

%% Optional Figure 3: general ABT, shoreline, and toe diagnostics
if SHOW_GENERAL_BOUNDARIES
    diagnosticTime = diagnosticTime(1:nDiagnostic);
    abtPosition = abtPosition(1:nDiagnostic);
    shorelinePosition = shorelinePosition(1:nDiagnostic);
    toePosition = toePosition(1:nDiagnostic);

    figure(3); clf;
    plot(diagnosticTime,abtPosition,'LineWidth',1.5,'DisplayName','ABT');
    hold on;
    plot(diagnosticTime,shorelinePosition,'LineWidth',1.5, ...
        'DisplayName','shoreline');
    plot(diagnosticTime,toePosition,'LineWidth',1.5,'DisplayName','toe');
    xlabel('time');
    ylabel('physical x position');
    title('Optional general moving-boundary diagnostics');
    grid on;
    legend('Location','best');
end

fprintf('Simulation completed in %d steps (t = %.1f).\n',step,step*dt);
fprintf('Recorded %d H=0.5 front-arrival positions.\n',nFront);
if nFront > 0
    fprintf('Last recorded proxy position = %.1f at t = %.1f.\n', ...
        frontPosition(end),frontTime(end));
end

%% Local helper: diagnostic ABT, shoreline, and toe positions
function [abt,shoreline,toe] = diagnoseBoundaries(x,H,eta,Z,Htol)
%DIAGNOSEBOUNDARIES Extract general 1D moving-boundary positions.
% The active deposit is the contiguous finite-thickness interval beginning at
% the most landward active cell.  ABT and toe are interpolated at H=Htol; the
% shoreline is interpolated at eta=Z within that interval.

active = find(H > Htol);
if isempty(active)
    abt = NaN; shoreline = NaN; toe = NaN;
    return;
end

i0 = active(1);
i1 = i0;
while i1 < numel(H) && H(i1+1) > Htol
    i1 = i1 + 1;
end

if i0 == 1
    abt = x(1);
else
    abt = interpLevel(H(i0-1),H(i0),x(i0-1),x(i0),Htol);
end

if i1 == numel(H)
    toe = x(end);
else
    toe = interpLevel(H(i1),H(i1+1),x(i1),x(i1+1),Htol);
end

phi = eta - Z;
activeInterval = i0:i1;
subaerial = activeInterval(phi(activeInterval) >= 0);
if isempty(subaerial)
    shoreline = NaN;
else
    iSh = subaerial(end);
    if iSh >= i1 || iSh == numel(x)
        shoreline = x(iSh);
    else
        shoreline = interpLevel(phi(iSh),phi(iSh+1), ...
            x(iSh),x(iSh+1),0.0);
    end
end
end

function xpos = interpLevel(v0,v1,x0,x1,target)
%INTERPLEVEL Linear interpolation of the position where v=target.
if abs(v1-v0) < 1.0e-30
    xpos = 0.5*(x0+x1);
else
    xpos = x0 + (target-v0)*(x1-x0)/(v1-v0);
end
end
