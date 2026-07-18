classdef geoenthalpy2d
%GEOENTHALPY2D Core 2D GeoEnthalpy-Delta model.
%
% All variables are nondimensional and beta-normalized as in Sect. 4 of the
% manuscript. The fixed non-erodible planar basement is E(x,y)=-x.
%
% The active-boundary diagnostics use a true four-neighbour connected-
% component filter. The retained component is associated with the feeder:
% it contains the most landward active cell within the feeder's lateral
% footprint. If no component intersects that footprint, the component nearest
% to the upstream feeder segment is selected, with sediment volume used as a
% tie breaker. Detached components remain in H and in the sediment budget but
% are excluded from ABT, shoreline, toe, and planform-geometry diagnostics.

methods(Static)

function v = version()
    v = '1.0.0';
end

function result = simulate(p,g,saveHistory)
    if nargin < 3; saveHistory = true; end
    x = g.x_min:g.dx:g.x_max;
    y = g.y_min:g.dy:g.y_max;
    nx = numel(x); ny = numel(y);
    basement = -x(:)*ones(1,ny);
    if isfield(g,'t_end') && ~isempty(g.t_end)
        tEnd = g.t_end;
    else
        tEnd = g.target_volume/p.Qin;
    end
    Dmax = max([p.Dtop_x p.Dtop_y p.Dfore_x p.Dfore_y eps]);
    dtStable = g.cfl/(2*Dmax*(1/g.dx^2 + 1/g.dy^2));
    nt = ceil(tEnd/dtStable);
    dt = tEnd/nt;

    if saveHistory
        saveTimes = 0:g.save_dt:tEnd;
        if isempty(saveTimes) || saveTimes(end) < tEnd-0.5*dt
            saveTimes = [saveTimes tEnd]; %#ok<AGROW>
        end
        saveSteps = unique(max(0,min(nt,round(saveTimes/dt))));
    else
        saveSteps = nt;
    end
    times = saveSteps*dt;
    nSave = numel(times);
    Hsave = zeros(nx,ny,nSave);
    boundaries = cell(1,nSave);
    centerABT = nan(1,nSave); centerSH = nan(1,nSave); centerTOE = nan(1,nSave);
    volume = nan(1,nSave); massError = nan(1,nSave);
    [~,j0] = min(abs(y));

    H = zeros(nx,ny);
    saveCounter = 1;
    feeder = abs(y) <= 0.5*p.feeder_width + 1e-12;
    if ~any(feeder); error('%s: feeder_width is smaller than grid spacing.',p.name); end

    for step = 0:nt
        tNow = step*dt;
        Z = geoenthalpy2d.seaLevel(p,tNow);
        eta = basement + H;
        while saveCounter <= nSave && step == saveSteps(saveCounter)
            b = geoenthalpy2d.diagnoseBoundaries(H,eta,Z,x,y,g.h_tol,feeder,g.dx,g.dy);
            Hsave(:,:,saveCounter) = H;
            boundaries{saveCounter} = b;
            centerABT(saveCounter) = b.abt(j0);
            centerSH(saveCounter) = b.shoreline(j0);
            centerTOE(saveCounter) = b.toe(j0);
            volume(saveCounter) = sum(H,'all')*g.dx*g.dy;
            expected = p.Qin*tNow;
            if expected > 0
                massError(saveCounter) = abs(volume(saveCounter)-expected)/expected;
            else
                massError(saveCounter) = 0;
            end
            saveCounter = saveCounter + 1;
        end
        if step == nt; break; end
        [qx,qy] = geoenthalpy2d.computeFluxes(H,basement,Z,p,g,y,dt);
        rate = (qx(1:nx,:) - qx(2:nx+1,:))/g.dx + ...
               (qy(:,1:ny) - qy(:,2:ny+1))/g.dy;
        H = max(H + dt*rate,0);
    end

    Hfinal = Hsave(:,:,end);
    etafinal = basement + Hfinal;
    metrics = geoenthalpy2d.geometryMetrics(p,g,x,y,Hfinal,etafinal,boundaries{end},times(end));

    result.p = p; result.g = g; result.x = x; result.y = y; result.basement = basement;
    result.times = times; result.H = Hfinal;
    if saveHistory; result.H_history = Hsave; else; result.H_history = []; end
    result.boundaries = boundaries;
    result.center_abt = centerABT; result.center_shoreline = centerSH; result.center_toe = centerTOE;
    result.volume = volume; result.mass_error = massError; result.metrics = metrics; result.dt = dt;

    result.diagnostics = struct();
    result.diagnostics.connectivity = struct();
    compCount = cellfun(@(b)b.component_count,boundaries);
    detached = cellfun(@(b)b.detached_fraction,boundaries);
    gaps = cellfun(@(b)b.row_gap_count,boundaries);
    result.diagnostics.connectivity.max_component_count = max(compCount);
    result.diagnostics.connectivity.max_detached_fraction = max(detached);
    result.diagnostics.connectivity.max_row_gap_count = max(gaps);
    result.diagnostics.connectivity.final_selection_mode = boundaries{end}.selection_mode;
    if saveHistory && strcmpi(p.sea_level.kind,'linear') && p.sea_level.rate > 0
        result.diagnostics.constant_slr = geoenthalpy2d.constantSlrDiagnostics(result);
    end
end

function Z = seaLevel(p,t)
    if isfield(p,'sea_level')
        sl = p.sea_level;
        if isfield(sl,'kind'); kind = sl.kind; else; kind = 'fixed'; end
        if isfield(sl,'value0'); z0 = sl.value0; else; z0 = 0; end
        if isfield(sl,'rate'); rate = sl.rate; else; rate = 0; end
    else
        kind = 'fixed'; z0 = 0; rate = 0;
        if isfield(p,'zdot'); kind = 'linear'; rate = p.zdot; end
    end
    switch lower(kind)
        case 'fixed';  Z = z0;
        case 'linear'; Z = z0 + rate*t;
        otherwise; error('Unknown sea-level kind: %s',kind);
    end
end

function [qx,qy] = computeFluxes(H,basement,Z,p,g,y,dt)
    [nx,ny] = size(H);
    eta = basement + H;
    qx = zeros(nx+1,ny); qy = zeros(nx,ny+1);
    feeder = abs(y) <= 0.5*p.feeder_width + 1e-12;
    qx(1,feeder) = p.Qin/(nnz(feeder)*g.dy);

    % Candidate signed lateral fluxes, positive in +y.
    for i = 1:nx
        for j = 1:ny-1
            slope = (eta(i,j)-eta(i,j+1))/g.dy;
            if slope >= 0; donorTop = eta(i,j) >= Z; else; donorTop = eta(i,j+1) >= Z; end
            if donorTop; D=p.Dtop_y; C=p.Ctop_y; else; D=p.Dfore_y; C=p.Cfore_y; end
            excess = abs(slope)-C;
            if excess > 0; qy(i,j+1)=D*geoenthalpy2d.signNonzero(slope)*excess; end
        end
    end

    % Lateral donor limiter.
    outY = max(-qy(:,1:ny),0)/g.dy + max(qy(:,2:ny+1),0)/g.dy;
    facY = min(1,(H/dt)./(outY+eps));
    for i = 1:nx
        for j = 1:ny-1
            face = qy(i,j+1);
            if face >= 0; qy(i,j+1)=face*facY(i,j); else; qy(i,j+1)=face*facY(i,j+1); end
        end
    end

    % Sequential downstream availability limiter.
    lateralNet = (qy(:,1:ny)-qy(:,2:ny+1))/g.dy;
    for i = 1:nx-1
        for j = 1:ny
            slope = (eta(i,j)-eta(i+1,j))/g.dx;
            if eta(i,j) >= Z; D=p.Dtop_x; C=p.Ctop_x; else; D=p.Dfore_x; C=p.Cfore_x; end
            candidate = D*max(slope-C,0);
            available = qx(i,j)+g.dx*(H(i,j)/dt+lateralNet(i,j));
            qx(i+1,j)=min(candidate,max(available,0));
        end
    end
end

function [mainMask,stats] = feederAssociatedComponent(H,hTol,feeder,dx,dy)
    active = H > hTol;
    totalActiveVolume = sum(H(active),'all')*dx*dy;
    if ~any(active,'all')
        mainMask = false(size(active));
        stats = struct('component_count',0,'selected_component_cells',0,'selected_volume',0, ...
            'detached_volume',0,'detached_fraction',0,'selection_mode','empty');
        return
    end
    [labels,components] = geoenthalpy2d.labelComponents4(active,H,feeder);
    hits = find([components.intersects_feeder_footprint]);
    if ~isempty(hits)
        best = hits(1);
        for kk = hits(2:end)
            if components(kk).min_feeder_i < components(best).min_feeder_i || ...
               (components(kk).min_feeder_i == components(best).min_feeder_i && components(kk).volume_weight > components(best).volume_weight)
                best = kk;
            end
        end
        mode = 'feeder-footprint';
    else
        best = 1;
        for kk = 2:numel(components)
            if components(kk).source_distance < components(best).source_distance || ...
               (components(kk).source_distance == components(best).source_distance && components(kk).volume_weight > components(best).volume_weight)
                best = kk;
            end
        end
        mode = 'nearest-feeder';
    end
    mainMask = labels == components(best).label;
    selectedVolume = sum(H(mainMask),'all')*dx*dy;
    detachedVolume = max(totalActiveVolume-selectedVolume,0);
    stats.component_count = numel(components);
    stats.selected_component_cells = nnz(mainMask);
    stats.selected_volume = selectedVolume;
    stats.detached_volume = detachedVolume;
    if totalActiveVolume > 0; stats.detached_fraction=detachedVolume/totalActiveVolume; else; stats.detached_fraction=0; end
    stats.selection_mode = mode;
end

function [labels,components] = labelComponents4(mask,H,feeder)
    [nx,ny] = size(mask);
    labels = zeros(nx,ny,'uint32');
    nActive = nnz(mask);
    qI = zeros(nActive,1); qJ = zeros(nActive,1);
    feederIdx = find(feeder);
    components = struct('label',{},'cells',{},'volume_weight',{},'min_i',{}, ...
        'min_feeder_i',{},'intersects_feeder_footprint',{},'source_distance',{});
    lab = 0;
    for i0 = 1:nx
        for j0 = 1:ny
            if ~mask(i0,j0) || labels(i0,j0)~=0; continue; end
            lab = lab+1; head=1; tail=1; qI(1)=i0; qJ(1)=j0; labels(i0,j0)=lab;
            ncell=0; vol=0; minI=nx+1; minFeederI=nx+1; sourceDist=inf;
            while head<=tail
                i=qI(head); j=qJ(head); head=head+1;
                ncell=ncell+1; vol=vol+H(i,j); minI=min(minI,i);
                if feeder(j); minFeederI=min(minFeederI,i); end
                if ~isempty(feederIdx); sourceDist=min(sourceDist,(i-1)+min(abs(feederIdx-j))); end
                if i>1 && mask(i-1,j) && labels(i-1,j)==0; tail=tail+1; qI(tail)=i-1; qJ(tail)=j; labels(i-1,j)=lab; end
                if i<nx && mask(i+1,j) && labels(i+1,j)==0; tail=tail+1; qI(tail)=i+1; qJ(tail)=j; labels(i+1,j)=lab; end
                if j>1 && mask(i,j-1) && labels(i,j-1)==0; tail=tail+1; qI(tail)=i; qJ(tail)=j-1; labels(i,j-1)=lab; end
                if j<ny && mask(i,j+1) && labels(i,j+1)==0; tail=tail+1; qI(tail)=i; qJ(tail)=j+1; labels(i,j+1)=lab; end
            end
            components(lab).label=lab; components(lab).cells=ncell; components(lab).volume_weight=vol;
            components(lab).min_i=minI; components(lab).min_feeder_i=minFeederI;
            components(lab).intersects_feeder_footprint=minFeederI<=nx;
            components(lab).source_distance=sourceDist;
        end
    end
end

function b = diagnoseBoundaries(H,eta,Z,x,y,hTol,feeder,dx,dy) %#ok<INUSD>
    [mainMask,cstats] = geoenthalpy2d.feederAssociatedComponent(H,hTol,feeder,dx,dy);
    ny = size(H,2);
    b.abt=nan(1,ny); b.shoreline=nan(1,ny); b.toe=nan(1,ny);
    rowGapCount=0;
    for j = 1:ny
        active=find(mainMask(:,j));
        if isempty(active); continue; end
        if numel(active)>1 && any(diff(active)>1); rowGapCount=rowGapCount+1; end
        i0=active(1); i1=active(end);
        if i0==1; b.abt(j)=x(1); else; b.abt(j)=geoenthalpy2d.interpLevel(H(i0-1,j),H(i0,j),x(i0-1),x(i0),hTol); end
        if i1==numel(x); b.toe(j)=x(end); else; b.toe(j)=geoenthalpy2d.interpLevel(H(i1,j),H(i1+1,j),x(i1),x(i1+1),hTol); end
        phi=eta(:,j)-Z;
        crossings=find(mainMask(1:end-1,j) & mainMask(2:end,j) & phi(1:end-1)>=0 & phi(2:end)<0);
        if ~isempty(crossings)
            ish=crossings(end); b.shoreline(j)=geoenthalpy2d.interpLevel(phi(ish),phi(ish+1),x(ish),x(ish+1),0);
        else
            wet=active(phi(active)>=0);
            if ~isempty(wet)
                ish=wet(end);
                if ish==numel(x); b.shoreline(j)=x(end); else; b.shoreline(j)=geoenthalpy2d.interpLevel(phi(ish),phi(ish+1),x(ish),x(ish+1),0); end
            end
        end
    end
    b.active_mask=mainMask;
    b.component_count=cstats.component_count;
    b.selected_component_cells=cstats.selected_component_cells;
    b.selected_volume=cstats.selected_volume;
    b.detached_volume=cstats.detached_volume;
    b.detached_fraction=cstats.detached_fraction;
    b.row_gap_count=rowGapCount;
    b.selection_mode=cstats.selection_mode;
end

function metrics = geometryMetrics(p,g,x,y,H,eta,b,time)
    [~,j0]=min(abs(y));
    volume=sum(H,'all')*g.dx*g.dy; expected=p.Qin*time;
    if expected>0; massError=abs(volume-expected)/expected; else; massError=0; end
    Z=geoenthalpy2d.seaLevel(p,time);
    activeY=any(b.active_mask,1);
    metrics.time=time; metrics.volume=volume; metrics.expected_volume=expected; metrics.mass_error=massError; metrics.final_sea_level=Z;
    metrics.center_abt=b.abt(j0); metrics.center_shoreline=b.shoreline(j0); metrics.center_toe=b.toe(j0);
    metrics.center_shore_to_toe=b.toe(j0)-b.shoreline(j0);
    metrics.fan_width=geoenthalpy2d.rangeOrNan(y(activeY));
    metrics.shoreline_width=geoenthalpy2d.rangeOrNan(y(isfinite(b.shoreline)));
    metrics.toe_width=geoenthalpy2d.rangeOrNan(y(isfinite(b.toe)));
    validABT=isfinite(b.abt); if any(validABT); metrics.landward_extent=min(b.abt(validABT)); else; metrics.landward_extent=NaN; end
    metrics.fan_length=metrics.center_toe-metrics.landward_extent;
    if isfinite(metrics.fan_width) && metrics.fan_length>0; metrics.width_length_ratio=metrics.fan_width/metrics.fan_length; else; metrics.width_length_ratio=NaN; end
    sourceToToe=metrics.center_toe-x(1);
    if isfinite(metrics.fan_width) && sourceToToe>0; metrics.opening_angle_deg=2*atan2d(0.5*metrics.fan_width,sourceToToe); else; metrics.opening_angle_deg=NaN; end
    if isfinite(metrics.fan_width) && metrics.fan_length>0; metrics.deposit_opening_angle_deg=2*atan2d(0.5*metrics.fan_width,metrics.fan_length); else; metrics.deposit_opening_angle_deg=NaN; end
    metrics.max_thickness=max(H,[],'all');
    topMask=(H>g.h_tol)&(eta>=Z); metrics.topset_volume=sum(H(topMask),'all')*g.dx*g.dy;
    metrics.foreset_volume=max(volume-metrics.topset_volume,0);
    if volume>0; metrics.foreset_fraction=metrics.foreset_volume/volume; else; metrics.foreset_fraction=NaN; end
    metrics.component_count=b.component_count; metrics.selected_component_cells=b.selected_component_cells;
    metrics.selected_volume=b.selected_volume; metrics.detached_volume=b.detached_volume; metrics.detached_fraction=b.detached_fraction;
    metrics.row_gap_count=b.row_gap_count; metrics.selection_mode=b.selection_mode;
end

function diag = constantSlrDiagnostics(result)
    t=result.times; r=result.center_abt; s=result.center_shoreline; u=result.center_toe; a=result.p.sea_level.rate;
    [~,iSR]=max(s,[],'omitnan'); [~,iToe]=max(u,[],'omitnan');
    iAuto=round(0.5*(iSR+iToe));
    rxi=r+a*t; sxi=s+a*t; tail=max(5,round(numel(t)/10));
    refs=[median(rxi(end-tail+1:end),'omitnan'),median(sxi(end-tail+1:end),'omitnan'),median(u(end-tail+1:end),'omitnan')];
    tol=max(2*result.g.dx,0.03); iPost=numel(t);
    for ii=iToe:numel(t)-2
        good=true;
        for kk=ii:min(ii+2,numel(t))
            if max(abs([rxi(kk)-refs(1),sxi(kk)-refs(2),u(kk)-refs(3)]))>tol; good=false; break; end
        end
        if good; iPost=ii; break; end
    end
    iAuto=max(iSR,min(iAuto,iPost));
    lateStart=max(iPost,round(0.75*(numel(t)-1))+1); late=lateStart:numel(t);
    diag.shoreline_reversal_index=iSR; diag.shoreline_reversal_time=t(iSR);
    diag.toe_abandonment_index=iToe; diag.toe_abandonment_time=t(iToe);
    diag.post_autobreak_index=iPost; diag.post_autobreak_time=t(iPost);
    diag.stage_indices=[iSR iAuto iPost]; diag.stage_times=t(diag.stage_indices);
    diag.stage_names={'progradation','autoretreat','post-autobreak'};
    diag.expected_translation_speed=-a;
    diag.late_abt_speed=geoenthalpy2d.linearSlope(t(late),r(late));
    diag.late_shoreline_speed=geoenthalpy2d.linearSlope(t(late),s(late));
    diag.late_toe_speed=geoenthalpy2d.linearSlope(t(late),u(late));
    diag.late_abt_speed_error=abs(diag.late_abt_speed+a);
    diag.late_shoreline_speed_error=abs(diag.late_shoreline_speed+a);
    diag.late_toe_speed_error=abs(diag.late_toe_speed);
    diag.late_indices=unique(round(linspace(iPost,numel(t),4))); diag.late_times=t(diag.late_indices);
    bRef=result.boundaries{end}; vals=[];
    for ii=diag.late_indices
        b=result.boundaries{ii}; vals=[vals,geoenthalpy2d.curveRMS(b.abt+a*t(ii),bRef.abt+a*t(end)),geoenthalpy2d.curveRMS(b.shoreline+a*t(ii),bRef.shoreline+a*t(end))]; %#ok<AGROW>
    end
    vals=vals(isfinite(vals)); if isempty(vals); diag.late_planform_collapse_rms=NaN; else; diag.late_planform_collapse_rms=sqrt(mean(vals.^2)); end
    if isfinite(diag.late_planform_collapse_rms)&&result.metrics.fan_width>0; diag.late_planform_collapse_normalized=diag.late_planform_collapse_rms/result.metrics.fan_width; else; diag.late_planform_collapse_normalized=NaN; end
end

function stages = chooseConstantSlrStages(result)
    stages=result.diagnostics.constant_slr.stage_indices;
end

function T = metricsTable(result)
    p=result.p; m=result.metrics;
    T=table(string(p.name),p.Qin,p.feeder_width,p.Ctop_x,p.Ctop_y,p.Cfore_x,p.Cfore_y,p.Dtop_x,p.Dtop_y,p.Dfore_x,p.Dfore_y, ...
        string(p.sea_level.kind),p.sea_level.rate,m.time,m.volume,m.expected_volume,m.mass_error,m.final_sea_level,m.center_abt,m.center_shoreline,m.center_toe,m.center_shore_to_toe, ...
        m.fan_width,m.shoreline_width,m.toe_width,m.landward_extent,m.fan_length,m.width_length_ratio,m.opening_angle_deg,m.deposit_opening_angle_deg,m.max_thickness, ...
        m.topset_volume,m.foreset_volume,m.foreset_fraction,m.component_count,m.selected_component_cells,m.selected_volume,m.detached_volume,m.detached_fraction,m.row_gap_count,string(m.selection_mode), ...
        'VariableNames',{'case','Qin','feeder_width','Ctop_x','Ctop_y','Cfore_x','Cfore_y','Dtop_x','Dtop_y','Dfore_x','Dfore_y','sea_level_kind','sea_level_rate','time','volume','expected_volume','mass_error','final_sea_level','center_abt','center_shoreline','center_toe','center_shore_to_toe','fan_width','shoreline_width','toe_width','landward_extent','fan_length','width_length_ratio','opening_angle_deg','deposit_opening_angle_deg','max_thickness','topset_volume','foreset_volume','foreset_fraction','component_count','selected_component_cells','selected_volume','detached_volume','detached_fraction','row_gap_count','selection_mode'});
end

function value = interpLevel(v0,v1,x0,x1,target)
    if abs(v1-v0)<1e-30; value=0.5*(x0+x1); else; value=x0+(target-v0)*(x1-x0)/(v1-v0); end
end
function s = signNonzero(v); if v>=0; s=1; else; s=-1; end; end
function v = rangeOrNan(vals); if numel(vals)>=2; v=max(vals)-min(vals); else; v=NaN; end; end
function s = linearSlope(t,v); good=isfinite(t)&isfinite(v); if nnz(good)>=3; c=polyfit(t(good),v(good),1); s=c(1); else; s=NaN; end; end
function e = curveRMS(a,b); good=isfinite(a)&isfinite(b); if nnz(good)>=3; e=sqrt(mean((a(good)-b(good)).^2)); else; e=NaN; end; end

end
end
