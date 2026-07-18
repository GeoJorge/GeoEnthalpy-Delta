classdef geoenthalpy1d
%GEOENTHALPY1D Core 1D GeoEnthalpy-Delta model and 3MB analytical solution.
%
% All variables are nondimensional and beta-normalized as in Sect. 4 of the
% manuscript. A planar basement is E(x) = -x, the imposed upstream 1D flux is
% R_ab, and critical slopes C are threshold slopes normalized by the physical
% basement slope beta.
%
% Static methods used by figure scripts:
%   result = geoenthalpy1d.simulate(p,g,saveTimes)
%   sol    = geoenthalpy1d.solve3MB(Rab,Ctop,Cfore,lambdaZ,Rnu,guess)
%   [r,s,u]= geoenthalpy1d.trajectories3MB(sol,t)
%   [x,h]  = geoenthalpy1d.profile3MB(sol,t)

methods(Static)

function v = version()
    v = '1.0.0';
end

function result = simulate(p,g,saveTimes)
    if nargin < 3 || isempty(saveTimes)
        saveTimes = 0:g.save_dt:g.t_end;
    end

    x = g.x_min:g.dx:g.x_max;
    E = -x;
    nx = numel(x);

    Dmax = max([p.Dtop, p.Dfore, eps]);
    dt_stable = g.cfl*g.dx^2/(2*Dmax);
    nt = ceil(g.t_end/dt_stable);
    dt = g.t_end/nt;

    saveSteps = unique(max(0,min(nt,round(saveTimes/dt))));
    times = saveSteps*dt;
    Hsave = zeros(numel(saveSteps),nx);
    abt = nan(size(times));
    shoreline = nan(size(times));
    toe = nan(size(times));

    H = zeros(1,nx);
    saveCounter = 1;

    for step = 0:nt
        tNow = step*dt;
        Z = geoenthalpy1d.seaLevel(p,tNow);
        eta = E + H;

        while saveCounter <= numel(saveSteps) && step == saveSteps(saveCounter)
            Hsave(saveCounter,:) = H;
            [abt(saveCounter), shoreline(saveCounter), toe(saveCounter)] = ...
                geoenthalpy1d.diagnoseBoundaries(x,H,eta,Z,g.h_tol);
            saveCounter = saveCounter + 1;
        end

        if step == nt
            break;
        end

        slope = (eta(1:end-1) - eta(2:end))/g.dx;
        donorTop = eta(1:end-1) >= Z;
        qCand = zeros(1,nx-1);
        qCand(donorTop) = p.Dtop*max(slope(donorTop) - p.Ctop, 0);
        qCand(~donorTop) = p.Dfore*max(slope(~donorTop) - p.Cfore, 0);

        q = zeros(1,nx+1);
        q(1) = p.Rab;
        for i = 1:nx-1
            available = q(i) + H(i)*g.dx/dt;
            q(i+1) = min(qCand(i), max(available,0));
        end
        q(nx+1) = 0;

        H = H + dt/g.dx*(q(1:end-1) - q(2:end));
        H(H < 0) = 0;
    end

    result.x = x;
    result.E = E;
    result.times = times;
    result.H = Hsave;
    result.eta = Hsave + E;
    result.Z = arrayfun(@(tt) geoenthalpy1d.seaLevel(p,tt), times);
    result.abt = abt;
    result.shoreline = shoreline;
    result.toe = toe;
    result.dt = dt;
    result.dx = g.dx;
end

function Z = seaLevel(p,t)
    % Return prescribed sea level for either the older flat parameter
    % structure or the newer nested p.sea_level structure used by the
    % Figure 8 script.
    if isfield(p,'sea_level')
        sl = p.sea_level;
        if isfield(sl,'kind'); kind = sl.kind; else; kind = 'fixed'; end
        if isfield(sl,'value0'); Z0 = sl.value0; elseif isfield(sl,'Z0'); Z0 = sl.Z0; else; Z0 = 0; end
        if isfield(sl,'lambda_z'); lambdaZ = sl.lambda_z; else; lambdaZ = 0; end
        if isfield(sl,'a'); a = sl.a; else; a = 0; end
        if isfield(sl,'amplitude'); amplitude = sl.amplitude; else; amplitude = 0; end
        if isfield(sl,'period'); period = sl.period; else; period = 1; end
        if isfield(sl,'start_time'); startTime = sl.start_time; else; startTime = 0; end
    else
        if isfield(p,'sea_kind'); kind = p.sea_kind; else; kind = 'sqrt'; end
        if isfield(p,'Z0'); Z0 = p.Z0; else; Z0 = 0; end
        if isfield(p,'lambda_z'); lambdaZ = p.lambda_z; else; lambdaZ = 0; end
        if isfield(p,'a'); a = p.a; else; a = 0; end
        if isfield(p,'amplitude'); amplitude = p.amplitude; else; amplitude = 0; end
        if isfield(p,'period'); period = p.period; else; period = 1; end
        if isfield(p,'start_time'); startTime = p.start_time; else; startTime = 0; end
    end

    switch lower(kind)
        case 'fixed'
            Z = Z0;
        case 'sqrt'
            Z = Z0 + 2*lambdaZ*sqrt(max(t,0));
        case 'linear'
            Z = Z0 + a*t;
        case 'sine_after'
            if t < startTime
                Z = Z0;
            else
                tau = t - startTime;
                Z = Z0 + amplitude*sin(2*pi*tau/period);
            end
        otherwise
            error('Unknown sea-level kind: %s', kind);
    end
end

function [r,s,u] = diagnoseBoundaries(x,H,eta,Z,Htol)
    active = find(H > Htol);
    if isempty(active)
        r = NaN; s = NaN; u = NaN; return;
    end

    i0 = active(1);
    i1 = i0;
    while i1 < numel(H) && H(i1+1) > Htol
        i1 = i1 + 1;
    end
    activeInterval = i0:i1;

    if i0 == 1
        r = x(1);
    else
        r = geoenthalpy1d.interpLevel(H(i0-1),H(i0),x(i0-1),x(i0),Htol);
    end

    if i1 == numel(H)
        u = x(end);
    else
        u = geoenthalpy1d.interpLevel(H(i1),H(i1+1),x(i1),x(i1+1),Htol);
    end

    phi = eta - Z;
    wet = activeInterval(phi(activeInterval) >= 0);
    if isempty(wet)
        s = NaN;
    else
        ish = wet(end);
        if ish == numel(x)
            s = x(end);
        else
            s = geoenthalpy1d.interpLevel(phi(ish),phi(ish+1),x(ish),x(ish+1),0);
        end
    end
end

function xlev = interpLevel(v0,v1,x0,x1,target)
    if abs(v1-v0) < 1e-30
        xlev = 0.5*(x0+x1);
    else
        xlev = x0 + (target-v0)*(x1-x0)/(v1-v0);
    end
end

function [ok,msg] = check3MBParameters(Rab,Ctop,Cfore,Rnu)
    % Necessary (not sufficient) conditions for the active 3MB branch.
    vals = [Rab Ctop Cfore Rnu];
    if any(~isfinite(vals))
        ok = false; msg = 'All analytical parameters must be finite.'; return;
    end
    if Rab <= 0
        ok = false; msg = 'The active 3MB solution requires R_ab > 0.'; return;
    end
    if Rnu <= 0
        ok = false; msg = 'The active 3MB solution requires R_nu > 0.'; return;
    end
    if Ctop < 0
        ok = false; msg = 'The manuscript formulation assumes C_top >= 0.'; return;
    end
    if Cfore <= 1
        ok = false; msg = 'A finite beta-normalized foreset toe requires C_fore > 1.'; return;
    end
    if Ctop >= 1
        ok = false; msg = 'The active topset branch requires C_top < 1.'; return;
    end
    if Rab + Ctop >= 1
        ok = false;
        msg = sprintf('The active 3MB branch requires R_ab + C_top < 1 (got %.6g). For C_top=%.6g, use R_ab < %.6g.',Rab+Ctop,Ctop,1-Ctop);
        return;
    end
    ok = true; msg = 'Necessary active-branch conditions are satisfied.';
end

function [sol,ok,msg] = trySolve3MB(Rab,Ctop,Cfore,lambdaZ,Rnu,guess)
    % Attempt the analytical branch without stopping the numerical model.
    if nargin < 6 || isempty(guess); guess = [0.6; 0.3; 0.8]; end
    sol = struct();
    [ok,msg] = geoenthalpy1d.check3MBParameters(Rab,Ctop,Cfore,Rnu);
    if ~ok; return; end
    try
        sol = geoenthalpy1d.solve3MB(Rab,Ctop,Cfore,lambdaZ,Rnu,guess);
    catch ME
        ok = false;
        msg = sprintf('No physical 3MB root was found: %s',ME.message);
        sol = struct();
        return;
    end
    [qT,qF] = geoenthalpy1d.fluxAdmissibility(sol,1000);
    if qT < -1e-8 || qF < -1e-8
        ok = false;
        msg = sprintf(['A mathematical 3MB root was found, but the active-branch flux is ' ...
            'inadmissible (min q_top=%.3e, min q_fore=%.3e).'],qT,qF);
        sol = struct();
        return;
    end
    ok = true; msg = 'Active 3MB analytical solution available.';
end

function sol = solve3MB(Rab,Ctop,Cfore,lambdaZ,Rnu,guess)
    % Solve the three-moving-boundary algebraic system without requiring
    % the Optimization Toolbox.  A damped Newton method with a finite-
    % difference Jacobian is used first from the supplied initial guess.
    % A deterministic multi-start set is used only if that first solve fails.
    if nargin < 6 || isempty(guess)
        guess = [0.6; 0.3; 0.8];
    end
    fun = @(y) geoenthalpy1d.residual3MB(y,Rab,Ctop,Cfore,lambdaZ,Rnu);

    % The figure scripts provide physically informed guesses close to the
    % desired branch.  Put that guess first so normal runs converge quickly.
    guesses = guess(:).';
    labList = [0.0 0.05 0.20 0.60 1.00 1.60];
    lshList = [-0.35 -0.10 0.05 0.20 0.40 0.75];
    sepList = [0.003 0.02 0.08 0.25 0.75 1.50];
    for a = labList
        for b = lshList
            for c = sepList
                guesses = [guesses; a b b+c]; %#ok<AGROW>
            end
        end
    end

    bestY = [NaN NaN NaN];
    bestNorm = Inf;
    solveTol = 1e-9;

    for ii = 1:size(guesses,1)
        [y,rn] = geoenthalpy1d.dampedNewton(fun,guesses(ii,:).',1e-11,100);
        physical = all(isfinite(y)) && y(1) >= -1e-3 && y(3) > y(2) + 1e-10;
        if physical && rn < bestNorm
            bestNorm = rn;
            bestY = y(:).';
        end
        if physical && rn <= solveTol
            break;
        end
    end

    if bestNorm > solveTol || any(~isfinite(bestY))
        error('solve3MB:NoSolution', ...
            ['No acceptable physical 3MB solution found. Best residual norm = %.3e. ' ...
             'Confirm that the supplied parameters are on an admissible analytical branch.'], ...
            bestNorm);
    end

    sol = geoenthalpy1d.coefficients3MB(Rab,Ctop,Cfore,lambdaZ,Rnu, ...
        bestY(1),bestY(2),bestY(3));
    sol.residual_norm = bestNorm;
end

function F = residual3MB(y,Rab,Ctop,Cfore,lambdaZ,Rnu)
    lab = y(1); lsh = y(2); lu = y(3);
    QT = Rab + Ctop;
    mu_s = lsh/sqrt(Rnu);
    mu_u = lu/sqrt(Rnu);
    Eerf = erf(lab) + erf(lsh);
    DT = exp(-lsh.^2) + sqrt(pi)*lsh*Eerf;
    DF = exp(-mu_s.^2) + sqrt(pi)*mu_s*(erf(mu_s)-erf(mu_u));
    AT = (lambdaZ + QT*lsh)/DT;
    AF = (lambdaZ + Cfore*lsh)/(sqrt(Rnu)*DF);
    f1 = AT*exp(-lab.^2) - lab*(1-QT);
    f2 = Rab - AT*sqrt(pi)*Eerf - Rnu*AF*sqrt(pi)*(erf(mu_u)-erf(mu_s));
    f3 = ((lambdaZ + Cfore*lsh)*exp(-mu_u.^2))/DF - (Cfore-1)*lu;
    F = [f1; f2; f3];
end

function sol = coefficients3MB(Rab,Ctop,Cfore,lambdaZ,Rnu,lab,lsh,lu)
    QT = Rab + Ctop;
    mu_s = lsh/sqrt(Rnu);
    mu_u = lu/sqrt(Rnu);
    Eerf = erf(lab) + erf(lsh);
    DT = exp(-lsh.^2) + sqrt(pi)*lsh*Eerf;
    DF = exp(-mu_s.^2) + sqrt(pi)*mu_s*(erf(mu_s)-erf(mu_u));
    AT = (lambdaZ + QT*lsh)/DT;
    AF = (lambdaZ + Cfore*lsh)/(sqrt(Rnu)*DF);
    sol.Rab = Rab; sol.Ctop = Ctop; sol.Cfore = Cfore; sol.lambda_z = lambdaZ; sol.Rnu = Rnu;
    sol.lab = lab; sol.lsh = lsh; sol.lu = lu; sol.mu_s = mu_s; sol.mu_u = mu_u;
    sol.AT = AT; sol.AF = AF; sol.DT = DT; sol.DF = DF; sol.Eerf = Eerf; sol.QT = QT;
end

function [r,s,u] = trajectories3MB(sol,t)
    sqt = sqrt(max(t,0));
    r = -2*sol.lab*sqt;
    s =  2*sol.lsh*sqt;
    u =  2*sol.lu*sqt;
end

function [x,h] = profile3MB(sol,t,n)
    if nargin < 3; n = 600; end
    xi = linspace(-sol.lab,sol.lsh,n);
    mu = linspace(sol.mu_s,sol.mu_u,n);
    etaT = sol.AT*(exp(-xi.^2) + sqrt(pi).*xi.*(erf(xi)+erf(sol.lab))) - sol.QT.*xi;
    etaF = sol.AF*(exp(-mu.^2) + sqrt(pi).*mu.*(erf(mu)-erf(sol.mu_u))) - sol.Cfore.*mu;
    xT = 2*sqrt(t).*xi;
    xF = 2*sqrt(sol.Rnu*t).*mu;
    hT = 2*sqrt(t).*etaT;
    hF = 2*sqrt(sol.Rnu*t).*etaF;
    x = [xT(:); xF(:)];
    h = [hT(:); hF(:)];
end

function [qTmin,qFmin] = fluxAdmissibility(sol,n)
    if nargin < 2; n = 1000; end
    xi = linspace(-sol.lab,sol.lsh,n);
    mu = linspace(sol.mu_s,sol.mu_u,n);
    qT = sol.Rab - sol.AT*sqrt(pi)*(erf(xi)+erf(sol.lab));
    qF = sol.Rnu*sol.AF*sqrt(pi)*(erf(sol.mu_u)-erf(mu));
    qTmin = min(qT);
    qFmin = min(qF);
end

function [bestY,bestNorm] = dampedNewton(fun,y0,tol,maxIter)
    % Toolbox-free damped Newton solver for the small analytical systems
    % used by the manuscript verification figures.
    if nargin < 3 || isempty(tol); tol = 1e-11; end
    if nargin < 4 || isempty(maxIter); maxIter = 100; end

    y = y0(:);
    bestY = y;
    F = fun(y);
    if all(isfinite(F))
        bestNorm = norm(F);
    else
        bestNorm = Inf;
    end

    for it = 1:maxIter %#ok<NASGU>
        F = fun(y);
        if ~all(isfinite(F)); break; end
        rn = norm(F);
        if rn < bestNorm
            bestNorm = rn;
            bestY = y;
        end
        if rn <= tol; break; end

        J = geoenthalpy1d.finiteDifferenceJacobian(fun,y);
        if ~all(isfinite(J(:))); break; end

        if rcond(J) < 1e-12
            delta = -pinv(J)*F;
        else
            delta = -J\F;
        end
        if ~all(isfinite(delta)); break; end

        accepted = false;
        alpha = 1.0;
        for ls = 1:25 %#ok<NASGU>
            yTry = y + alpha*delta;
            FTry = fun(yTry);
            if all(isfinite(FTry)) && norm(FTry) < rn
                y = yTry;
                accepted = true;
                break;
            end
            alpha = 0.5*alpha;
        end

        % Levenberg-Marquardt fallback when the Newton direction does not
        % decrease the residual norm.
        if ~accepted
            JTJ = J.'*J;
            rhs = -J.'*F;
            lambdaList = [1e-10 1e-8 1e-6 1e-4 1e-2 1 100];
            for lambda = lambdaList
                deltaLM = (JTJ + lambda*eye(numel(y)))\rhs;
                alpha = 1.0;
                for ls = 1:20 %#ok<NASGU>
                    yTry = y + alpha*deltaLM;
                    FTry = fun(yTry);
                    if all(isfinite(FTry)) && norm(FTry) < rn
                        y = yTry;
                        accepted = true;
                        break;
                    end
                    alpha = 0.5*alpha;
                end
                if accepted; break; end
            end
        end

        if ~accepted; break; end
    end

    % Always return the best iterate, not merely the last trial point.
    bestY = bestY(:);
end

function J = finiteDifferenceJacobian(fun,y)
    y = y(:);
    F0 = fun(y);
    m = numel(F0);
    n = numel(y);
    J = nan(m,n);
    for j = 1:n
        h = 1e-6*(1 + abs(y(j)));
        yp = y; ym = y;
        yp(j) = yp(j) + h;
        ym(j) = ym(j) - h;
        Fp = fun(yp);
        Fm = fun(ym);
        J(:,j) = (Fp - Fm)/(2*h);
    end
end


function sol = solveVerticalForeset(Rab,lambdaZ,guess)
    % Toolbox-free solution of the vertical-foreset limiting system.
    if nargin < 3 || isempty(guess)
        guess = [0.2; 0.2];
    end
    fun = @(y) geoenthalpy1d.residualVertical(y,Rab,lambdaZ);
    guesses = guess(:).';
    labList = [0.0 0.05 0.20 0.60 1.00];
    lshList = [-0.30 -0.05 0.05 0.20 0.45 0.80];
    for a = labList
        for b = lshList
            guesses = [guesses; a b]; %#ok<AGROW>
        end
    end

    bestY = [NaN NaN];
    bestNorm = Inf;
    solveTol = 1e-9;
    for ii = 1:size(guesses,1)
        [y,rn] = geoenthalpy1d.dampedNewton(fun,guesses(ii,:).',1e-11,100);
        physical = all(isfinite(y)) && y(1) >= -1e-8;
        if physical && rn < bestNorm
            bestNorm = rn;
            bestY = y(:).';
        end
        if physical && rn <= solveTol
            break;
        end
    end

    if bestNorm > solveTol || any(~isfinite(bestY))
        error('solveVerticalForeset:NoSolution', ...
            'No acceptable vertical-foreset solution found. Best residual norm = %.3e.', ...
            bestNorm);
    end
    sol.Rab = Rab;
    sol.lambda_z = lambdaZ;
    sol.lab = bestY(1);
    sol.lsh = bestY(2);
    sol.residual_norm = bestNorm;
end

function F = residualVertical(y,Rab,lambdaZ)
    lab = y(1); lsh = y(2);
    Eerf = erf(lab) + erf(lsh);
    D = exp(-lsh.^2) + sqrt(pi)*lsh*Eerf;
    f1 = ((lambdaZ + Rab*lsh)*exp(-lab.^2))/D - lab*(1 - Rab);
    f2 = (Rab*exp(-lsh.^2) - lambdaZ*sqrt(pi)*Eerf)/D - 2*lsh*(lsh + lambdaZ);
    F = [f1; f2];
end

function sol = gradedVerticalSolution(Rab)
    lambdaZ = -0.5*sqrt(2*Rab^3/(1 - Rab));
    sol.Rab = Rab;
    sol.lambda_z = lambdaZ;
    sol.lab = 0;
    sol.lsh = -lambdaZ/Rab;
    sol.residual_norm = 0;
end

function [r,s] = trajectoriesVertical(sol,t)
    sqt = sqrt(max(t,0));
    r = -2*sol.lab*sqt;
    s =  2*sol.lsh*sqt;
end

function [x,h,xv,hv] = profileVertical(sol,t,n)
    if nargin < 3; n = 600; end
    Rab = sol.Rab;
    lambdaZ = sol.lambda_z;
    lab = sol.lab;
    lsh = sol.lsh;
    xi = linspace(-lab,lsh,n);
    Eerf = erf(lab) + erf(lsh);
    D = exp(-lsh.^2) + sqrt(pi)*lsh*Eerf;
    AT = (lambdaZ + Rab*lsh)/D;
    eta = AT*(exp(-xi.^2) + sqrt(pi).*xi.*(erf(xi)+erf(lab))) - Rab.*xi;
    x = 2*sqrt(t).*xi;
    h = 2*sqrt(t).*eta;
    s = 2*lsh*sqrt(t);
    Z = 2*lambdaZ*sqrt(t);
    xv = [s; s];
    hv = [Z; -s];
end



function [ok,msg] = checkPostAutobreakParameters(Rab,Ctop,a,Dtop)
    if nargin < 4 || isempty(Dtop); Dtop = 1.0; end
    vals = [Rab Ctop a Dtop];
    if any(~isfinite(vals))
        ok = false; msg = 'All post-autobreak parameters must be finite.'; return;
    end
    if a <= 0
        ok = false; msg = 'The translating post-autobreak solution requires a > 0.'; return;
    end
    if Dtop <= 0
        ok = false; msg = 'The translating post-autobreak solution requires D_top > 0.'; return;
    end
    if Rab < 0
        ok = false; msg = 'The imposed upstream flux R_ab cannot be negative.'; return;
    end
    if Ctop < 0
        ok = false; msg = 'The manuscript formulation assumes C_top >= 0.'; return;
    end
    if Ctop >= 1
        ok = false; msg = 'The active topset solution requires C_top < 1.'; return;
    end
    if Ctop + Rab/Dtop >= 1
        ok = false; msg = sprintf('The active topset solution requires C_top + R_ab/D_top < 1 (got %.6g). Use R_ab < %.6g.',Ctop+Rab/Dtop,Dtop*(1-Ctop)); return;
    end
    ok = true; msg = 'Post-autobreak analytical conditions are satisfied.';
end

function [sol,ok,msg] = tryPostAutobreakSolution(Rab,Ctop,a,Dtop)
    if nargin < 4 || isempty(Dtop); Dtop = 1.0; end
    sol = struct();
    [ok,msg] = geoenthalpy1d.checkPostAutobreakParameters(Rab,Ctop,a,Dtop);
    if ~ok; return; end
    try
        sol = geoenthalpy1d.postAutobreakSolution(Rab,Ctop,a,Dtop);
        ok = true; msg = 'Post-autobreak analytical solution available.';
    catch ME
        ok = false; msg = sprintf('Post-autobreak analytical solution unavailable: %s',ME.message);
        sol = struct();
    end
end

function sol = postAutobreakSolution(Rab,Ctop,a,Dtop)
    % Beta-normalized post-autobreak translating topset solution for Z(t)=a*t.
    % This is an asymptotic active-topset solution. It predicts ABT and SH
    % trajectories but not the inherited abandoned toe position.
    if nargin < 4 || isempty(Dtop); Dtop = 1.0; end
    if a <= 0
        error('postAutobreakSolution:InvalidInput','a must be positive.');
    end
    if Dtop <= 0
        error('postAutobreakSolution:InvalidInput','Dtop must be positive.');
    end
    if Ctop >= 1 || (Ctop + Rab/Dtop) >= 1
        error('postAutobreakSolution:InvalidInput','Require Ctop < 1 and Ctop + Rab/Dtop < 1.');
    end
    xi_sh = Rab/a;
    k = a/Dtop;
    xi_abt = xi_sh + (1.0/k)*log((1.0 - Ctop - Rab/Dtop)/(1.0 - Ctop));
    sol.Rab = Rab;
    sol.Ctop = Ctop;
    sol.a = a;
    sol.Dtop = Dtop;
    sol.xi_abt = xi_abt;
    sol.xi_sh = xi_sh;
    sol.r_star = xi_abt;
    sol.s_star = xi_sh;
    sol.speed = a;
    sol.Rslope = Ctop + Rab/Dtop;
end

function [r,s] = trajectoriesPostAutobreak(sol,t)
    r = sol.xi_abt - sol.a.*t;
    s = sol.xi_sh - sol.a.*t;
end

function [x,eta] = profilePostAutobreak(sol,t,n)
    if nargin < 3; n = 400; end
    xi = linspace(sol.xi_abt,sol.xi_sh,n);
    k = sol.a/sol.Dtop;
    phi = -xi + sol.xi_sh + (1.0 - sol.Ctop)*(exp(k*(xi - sol.xi_sh)) - 1.0)/k;
    x = xi - sol.a*t;
    eta = sol.a*t + phi;
end

end
end
