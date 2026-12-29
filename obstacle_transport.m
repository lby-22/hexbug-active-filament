% Ring and array parameters.
p = struct();
p.DOF = 16;
p.eta = 10;
p.eta_theta = 10;
p.ell = 1;
p.kappa = 1;
p.Gamma = 3;
p.Lagrange_multiplier = 2;
p.a_particle = 0.35;
p.k_obs = 500;
p.k_wall = 500;
p.k_self = 500;
p.k_adjacent = 500;
p.mu_theta_contact = 0.035;
p.mu_rc_contact = 1;
p.F = [0.080000000000000016, 0.55736637765949826, 0.46483456176893961, 0.11798190807304221, ...
    0.080000000000000016, 0.085346136605636128, 0.087707377291778868, 0.24010708593344296, ...
    1.491681553892745, 1.0862589984537541, 1.1078355651805576, 1.4758408760285655, ...
    1.5535607031102123, 1.6151251905407173, 1.4090200260891437, 1.083522361613807].';
p.phi = [1.340758530667244, pi/2, 1.340758530667244, pi/4, ...
    0.23003779612765252, 0, 0.23003779612765241, pi/4, ...
    1.340758530667244, pi/2, 1.3407585306672447, 0.78539816339744861, ...
    0.23003779612765218, 0, 0.23003779612765174, 0.78539816339744795].';
theta0 = [1.4432004239291594, 2.8477188861850955, 2.9370433134573837, 2.9183530741688473, ...
    3.0618732140390477, 3.1531738432954795, 3.0742143719965669, 3.1098287397028699, ...
    4.6020006853164288, 5.9759542869522102, 6.0314716451149737, 6.1331722229281747, ...
    6.0841279968435735, 6.1841275030284519, 6.2930192651859356, 6.284519815129733].';
rc0 = [37.357363634063503, 21.100290170700134];

reference_rho = 0.025;
reference_radius = 0.55;
reference_a = reference_radius/sqrt(sqrt(3)*reference_rho/(2*pi));
a = reference_a;
cells = [5,5];
rho_values = unique([0.020:0.002:0.040,0.025]);
gap_over_a_values = [0,0.25,0.50,0.75,0.90,1,1.25,1.50];

% Integration and classification settings.
cfg.dt = 0.02;
cfg.save_stride = 500;
cfg.visit_stride = 200;
cfg.check_stride = 50000;
cfg.initial_steps = 200000;
cfg.plateau_steps = 150000;
cfg.hard_limit = 2000000;
cfg.edge_observation_limit = 4000000;
cfg.edge_target_laps = 3;
cfg.visit_shell = 0.10*p.ell;
cfg.initial_gap_tolerance = 1e-10;
cfg.tail_fraction = 0.50;
cfg.smoothing_samples = 5;
cfg.local_extent_over_a = 2;
cfg.jammed_extent_over_a = 0.15;
cfg.jammed_speed = 1e-4;
cfg.jammed_area_relative_std = 0.003;
cfg.edgeBandA = 0.80;
cfg.edge_residence = 0.70;
cfg.edge_net_laps = 0.70;
cfg.edge_coherence = 0.60;
cfg.edge_candidate_laps = 0.25;
cfg.edgePhaseSmoothingSamples = 41;
cfg.boundaryStepDeadbandA = 1e-3;
plot_centroid_paths = false;
plot_parameter_maps = true;

tau = p.eta*p.ell^2/p.kappa;
output_folder = fullfile(fileparts(mfilename('fullpath')),mfilename);
if ~isfolder(output_folder), mkdir(output_folder); end
rho_values = unique(rho_values(:).');
gap_over_a_values = unique(gap_over_a_values(:).');
assert(all(rho_values>0) && all(gap_over_a_values>=0), ...
    'Area fractions must be positive and clearances nonnegative.');

% Fixed triangular lattice and wall normals.
a1 = [a,0]; a2 = [a/2,sqrt(3)*a/2];
[i,j] = ndgrid(0:cells(1),0:cells(2));
p.obs = i(:)*a1+j(:)*a2;
p.Nobs = size(p.obs,1);
hull_indices = convhull(p.obs(:,1),p.obs(:,2));
env.a_lat = a;
env.hull = p.obs(hull_indices(1:end-1),:);
n1 = [-a1(2),a1(1)]; n2 = [-a2(2),a2(1)];
normals = [n1/norm(n1);n2/norm(n2)];
projection = p.obs*normals.';
r0 = reconstruct_ring(theta0,rc0,p.ell);
self_gap = inf;
for i = 1:p.DOF-1
    self_gap = min(self_gap,min(vecnorm(r0(i,:)-r0(i+1:end,:),2,2))-2*p.a_particle);
end
[in,on] = inpolygon(p.obs(:,1),p.obs(:,2),r0(:,1),r0(:,2));
pillar_distance = inf(p.Nobs,1);
link_distance = inf(p.Nobs,1);
for i = 1:p.DOF
    pillar_distance = min(pillar_distance,vecnorm(r0(i,:)-p.obs,2,2));
    link = r0(mod(i,p.DOF)+1,:)-r0(i,:);
    z = max(0,min(1,(p.obs-r0(i,:))*link.'/max(sum(link.^2),eps)));
    link_distance = min(link_distance,vecnorm(p.obs-r0(i,:)-z.*link,2,2));
end
spatial_labels = ["local","extended","edge flow","jammed","unresolved","infeasible"];
grid_size = [numel(gap_over_a_values),numel(rho_values)];
phase_id = nan(grid_size); coverage = nan(grid_size); full_time_over_tau = nan(grid_size);
edge_laps = nan(grid_size); edge_residence = nan(grid_size); edge_coherence = nan(grid_size);
duration_over_tau = nan(grid_size); extent_over_a = nan(grid_size);
status = strings(grid_size); direction = strings(grid_size);

% Density and clearance scan.
for iy = 1:grid_size(1)
    gap_over_a = gap_over_a_values(iy);
    for ix = 1:grid_size(2)
        rho = rho_values(ix);
        p.Robs = a*sqrt(sqrt(3)*rho/(2*pi));
        if a == reference_a && abs(rho-reference_rho)<1e-12
            p.Robs = reference_radius;
        end
        assert(2*p.Robs < a,'Neighboring pillars must not overlap.');
        gap = a*gap_over_a;
        low = min(projection,[],1)-p.Robs-gap;
        high = max(projection,[],1)+p.Robs+gap;
        wall = struct('n1',normals(1,:),'n2',normals(2,:), ...
            'q1min',low(1),'q1max',high(1),'q2min',low(2),'q2max',high(2));
        wall.vertices = (normals\[low(1),high(1),high(1),low(1); ...
            low(2),low(2),high(2),high(2)]).';
        env.wall = wall;
        q = r0*normals.';
        wall_gap = min([q-low;high-q],[],'all')-p.a_particle;
        obstacle_gap = min(pillar_distance)-p.Robs-p.a_particle;
        if min([wall_gap,obstacle_gap,self_gap]) < -cfg.initial_gap_tolerance ...
                || any(in|on) || any(link_distance<p.Robs-cfg.initial_gap_tolerance)
            phase_id(iy,ix) = 6; status(iy,ix) = "INFEASIBLE";
            continue
        end

        theta = theta0; rc = rc0; step = 0; last_visit = 0;
        obs_start = Inf; full_step = Inf; obs_end = Inf;
        visited = false(p.Nobs,1); first_visit_step = nan(p.Nobs,1);
        [visited,first_visit_step] = update_obstacle_visits(theta,rc,p,cfg.visit_shell,visited,first_visit_step,step);
        if all(visited), full_step = 0; end
        s = 1; save_steps = 0; center = mean(r0,1);
        area = polyarea(r0(:,1),r0(:,2));
        rhs = @(th,c) rhs_fbc_hardwall(th,c,p,env);
        stop_reason = "HARD_LIMIT_UNRESOLVED";

        % Advance dynamics and check stopping events.
        while true
            obs_active = isfinite(obs_start);
            full_known = isfinite(full_step);
            full_ready = full_known && step >= 2*full_step;
            at_check = step >= cfg.initial_steps && mod(step,cfg.check_stride)==0;
            if at_check || step == 2*full_step || step == obs_end
                plateau = step >= cfg.initial_steps && step-last_visit >= cfg.plateau_steps;
                if ~obs_active && (plateau || full_known)
                    tail = floor((1-cfg.tail_fraction)*s)+1:s;
                    flow = boundary_flow_metrics(center(tail,:),save_steps(tail),env,cfg);
                    candidate = flow.edge_residence_fraction>=cfg.edge_residence && ...
                        flow.directional_coherence>=cfg.edge_coherence && ...
                        abs(flow.net_boundary_laps)>=cfg.edge_candidate_laps;
                    if candidate
                        obs_start = save_steps(s);
                        obs_end = obs_start+cfg.edge_observation_limit;
                        obs_active = true;
                    elseif plateau && ~full_known
                        stop_reason = "NO_NEW_VISIT_PLATEAU";
                        break
                    end
                end
                if full_ready && ~obs_active
                    stop_reason = "FULL_COVERAGE_FOLLOWUP_COMPLETED";
                    break
                end
                if obs_active && (~full_known || full_ready)
                    ids = save_steps >= obs_start;
                    flow = boundary_flow_metrics(center(ids,:),save_steps(ids),env,cfg);
                    if flow.completed_laps>=cfg.edge_target_laps && ...
                            flow.edge_residence_fraction>=cfg.edge_residence && ...
                            flow.directional_coherence>=cfg.edge_coherence
                        if full_known, stop_reason = "FULL_COVERAGE_AND_EDGE_LAPS_COMPLETED";
                        else, stop_reason = "EDGE_LAP_OBSERVATION_COMPLETED"; end
                        break
                    elseif step >= obs_end
                        stop_reason = "EDGE_OBSERVATION_LIMIT_REACHED";
                        break
                    end
                end
            end
            limit = cfg.hard_limit;
            if full_known, limit = max(limit,2*full_step); end
            if obs_active, limit = max(limit,obs_end); end
            if step >= limit, break; end

            [theta,rc] = seven_stage_explicit_step(rhs,theta,rc,cfg.dt);
            step = step+1;
            if mod(step,cfg.visit_stride)==0
                [visited,first_visit_step,new_visits] = update_obstacle_visits( ...
                    theta,rc,p,cfg.visit_shell,visited,first_visit_step,step);
                if new_visits>0, last_visit = step; end
                if ~full_known && all(visited), full_step = step; end
            end
            if mod(step,cfg.save_stride)==0
                r = reconstruct_ring(theta,rc,p.ell);
                s = s+1; save_steps(s,1) = step; %#ok<SAGROW>
                center(s,:) = mean(r,1); %#ok<SAGROW>
                area(s,1) = polyarea(r(:,1),r(:,2)); %#ok<SAGROW>
            end
        end
        r_final = reconstruct_ring(theta,rc,p.ell);
        if save_steps(end)~=step
            save_steps(end+1,1) = step;
            center(end+1,:) = mean(r_final,1);
            area(end+1,1) = polyarea(r_final(:,1),r_final(:,2));
        end

        % Spatial extent, coverage, and directed boundary circulation.
        tail = floor((1-cfg.tail_fraction)*numel(save_steps))+1:numel(save_steps);
        ids = tail;
        if numel(ids)<2, ids = 1:numel(save_steps); end
        smooth_center = movmean(center(ids,:),cfg.smoothing_samples,1);
        extent = norm(max(smooth_center,[],1)-min(smooth_center,[],1))/a;
        speed = sum(vecnorm(diff(smooth_center),2,2))/a ...
            /max((save_steps(ids(end))-save_steps(ids(1)))*cfg.dt,eps);
        area_cv = NaN;
        if numel(tail)>=16, area_cv = std(area(tail))/(abs(mean(area(tail)))+eps); end
        ids = tail;
        if isfinite(obs_start), ids = find(save_steps>=obs_start); end
        flow = boundary_flow_metrics(center(ids,:),save_steps(ids),env,cfg);
        if stop_reason=="HARD_LIMIT_UNRESOLVED"
            id = 5;
        elseif extent<=cfg.jammed_extent_over_a && speed<=cfg.jammed_speed && ...
                area_cv<=cfg.jammed_area_relative_std
            id = 4;
        elseif flow.edge_residence_fraction>=cfg.edge_residence && ...
                abs(flow.net_boundary_laps)>=cfg.edge_net_laps && flow.directional_coherence>=cfg.edge_coherence
            id = 3;
            if flow.net_boundary_laps<0, direction(iy,ix) = "CW"; else, direction(iy,ix) = "CCW"; end
        elseif extent<=cfg.local_extent_over_a
            id = 1;
        else
            id = 2;
        end
        phase_id(iy,ix) = id;
        status(iy,ix) = stop_reason;
        coverage(iy,ix) = nnz(visited)/p.Nobs;
        if isfinite(full_step), full_time_over_tau(iy,ix) = full_step*cfg.dt/tau; end
        duration_over_tau(iy,ix) = step*cfg.dt/tau;
        extent_over_a(iy,ix) = extent;
        edge_laps(iy,ix) = flow.net_boundary_laps;
        edge_residence(iy,ix) = flow.edge_residence_fraction;
        edge_coherence(iy,ix) = flow.directional_coherence;
        mode = spatial_labels(id);
        if all(visited), mode = [mode,"full coverage"]; end
        trajectory = struct('time_over_tau',save_steps*cfg.dt/tau,'center_over_ell',center/p.ell, ...
            'initial_shape_over_ell',r0/p.ell,'final_shape_over_ell',r_final/p.ell, ...
            'walls_over_ell',wall.vertices/p.ell,'pillars_over_ell',p.obs/p.ell, ...
            'pillar_radius_over_ell',p.Robs/p.ell,'first_visit_time_over_tau',first_visit_step*cfg.dt/tau, ...
            'spatial_phase',spatial_labels(id),'mode_labels',mode,'full_coverage',all(visited),'coverage',coverage(iy,ix), ...
            'edge_direction',direction(iy,ix),'status',stop_reason,'rho',rho,'gap_over_a',gap_over_a);
        base = sprintf('rho_%0.9g_gap_%0.9g',rho,gap_over_a);
        save(fullfile(output_folder,[base '.mat']),'trajectory');
        if plot_centroid_paths
            f = figure('Visible','off','Color','w'); ax = axes(f); hold(ax,'on');
            w = wall.vertices([1:4,1],:)/p.ell;
            plot(ax,w(:,1),w(:,2),'k-','LineWidth',0.65);
            t_circle = linspace(0,2*pi,61);
            for k = 1:p.Nobs
                plot(ax,(p.obs(k,1)+p.Robs*cos(t_circle))/p.ell, ...
                    (p.obs(k,2)+p.Robs*sin(t_circle))/p.ell,'Color',[0.55,0.55,0.55],'LineWidth',0.6);
            end
            plot(ax,center(:,1)/p.ell,center(:,2)/p.ell,'k-','LineWidth',0.65);
            axis(ax,'equal'); axis(ax,'off');
            x_bar = min(w(:,1)); y_bar = min(w(:,2))-1;
            plot(ax,x_bar+[0,5],[y_bar,y_bar],'k-','LineWidth',0.8);
            text(ax,x_bar+2.5,y_bar,'$5\ell$','Interpreter','latex', ...
                'FontSize',9,'HorizontalAlignment','center','VerticalAlignment','top');
            saveas(f,fullfile(output_folder,[base '.svg']),'svg'); close(f);
        end
    end
end

% Scan tables and discrete cell maps.
[R,G] = meshgrid(rho_values,gap_over_a_values);
phase_name = spatial_labels(phase_id(:)).';
full_coverage = coverage==1;
mode_labels = phase_name(:);
mode_labels(full_coverage(:)) = mode_labels(full_coverage(:)) + ", full coverage";
summary = table(R(:),G(:),phase_name(:),mode_labels,coverage(:),full_coverage(:), ...
    full_time_over_tau(:),direction(:),edge_laps(:),edge_residence(:),edge_coherence(:), ...
    extent_over_a(:),duration_over_tau(:),status(:), ...
    'VariableNames',{'rho','gap_over_a','spatial_phase','mode_labels','coverage','full_coverage', ...
    'first_full_time_over_tau','edge_direction','net_laps','edge_residence','edge_coherence', ...
    'extent_over_a','duration_over_tau','status'});
writetable(summary,fullfile(output_folder,'scan_summary.csv'));
save(fullfile(output_folder,'scan_summary.mat'),'summary','rho_values','gap_over_a_values', ...
    'phase_id','spatial_labels','coverage','full_coverage','a','cells','cfg','p','theta0','rc0');
if plot_parameter_maps
    phase_colors = [0.77,0.77,0.77;0.28,0.56,0.74;0.79,0.29,0.20; ...
        0.2,0.2,0.2;0.90,0.76,0.37;0.95,0.95,0.95];
    re = cell_edges(rho_values,max(0.001,0.05*rho_values(1)));
    ge = cell_edges(gap_over_a_values,0.10);
    for map = 1:2
        f = figure('Visible','off','Color','w');
        ax = axes(f,'Box','on','TickDir','in','FontName','Times New Roman','FontSize',9,'LineWidth',0.6);
        hold(ax,'on');
        for iy = 1:grid_size(1)
            for ix = 1:grid_size(2)
                X = re([ix,ix+1,ix+1,ix]); Y = ge([iy,iy,iy+1,iy+1]);
                if map==1
                    patch(ax,X,Y,phase_colors(phase_id(iy,ix),:),'EdgeColor','none');
                elseif isfinite(coverage(iy,ix))
                    patch(ax,X,Y,coverage(iy,ix),'EdgeColor','none');
                end
                if map==2 && full_coverage(iy,ix)
                    plot(ax,rho_values(ix),gap_over_a_values(iy),'k*','LineWidth',0.65);
                end
            end
        end
        if map==1
            colormap(ax,phase_colors); clim(ax,[0.5,size(phase_colors,1)+0.5]);
            colorbar(ax,'Ticks',1:size(phase_colors,1),'TickLabels',spatial_labels);
            name = 'spatial_phase.svg';
        else
            colormap(ax,parula(37)); clim(ax,[0,1]); cb = colorbar(ax);
            cb.Label.String = 'Coverage'; name = 'coverage.svg';
        end
        xlim(ax,re([1,end])); ylim(ax,ge([1,end])); ax.Layer = 'top';
        xlabel(ax,'$\rho$','Interpreter','latex'); ylabel(ax,'$g/a$','Interpreter','latex');
        saveas(f,fullfile(output_folder,name),'svg'); close(f);
    end
end

function e = cell_edges(x,half_width)
% Nonuniform parameter cell edges.
    if isscalar(x)
        e = [max(0,x-half_width),x+half_width];
    else
        e = [max(0,x(1)-(x(2)-x(1))/2),(x(1:end-1)+x(2:end))/2,x(end)+(x(end)-x(end-1))/2];
    end
end


function [theta_next,rc_next] = seven_stage_explicit_step(rhs_fun,theta0,rc0,dt)
    theta0=theta0(:); rc0=rc0(:).'; N=numel(theta0);
    nu=1/4; sqrt21=sqrt(21); gtheta=zeros(N,7); grc=zeros(7,2);
    for stage=1:7
        switch stage
            case 1
                theta_stage=theta0; rc_stage=rc0;
            case 2
                theta_stage=theta0+nu*gtheta(:,1);
                rc_stage=rc0+nu*grc(1,:);
            case 3
                theta_stage=theta0+((4*nu-1)*gtheta(:,1)+gtheta(:,2))/(8*nu);
                rc_stage=rc0+((4*nu-1)*grc(1,:)+grc(2,:))/(8*nu);
            case 4
                theta_stage=theta0+((10*nu-2)*gtheta(:,1)+2*gtheta(:,2)+ ...
                    8*nu*gtheta(:,3))/(27*nu);
                rc_stage=rc0+((10*nu-2)*grc(1,:)+2*grc(2,:)+ ...
                    8*nu*grc(3,:))/(27*nu);
            case 5
                theta_stage=theta0+(-(77*nu-56+(17*nu-8)*sqrt21)*gtheta(:,1) ...
                    -8*(7+sqrt21)*gtheta(:,2)+48*(7+sqrt21)*nu*gtheta(:,3) ...
                    -3*(21+sqrt21)*nu*gtheta(:,4))/(392*nu);
                rc_stage=rc0+(-(77*nu-56+(17*nu-8)*sqrt21)*grc(1,:) ...
                    -8*(7+sqrt21)*grc(2,:)+48*(7+sqrt21)*nu*grc(3,:) ...
                    -3*(21+sqrt21)*nu*grc(4,:))/(392*nu);
            case 6
                theta_stage=theta0+(-5*(287*nu-56-(59*nu-8)*sqrt21)*gtheta(:,1) ...
                    -40*(7-sqrt21)*gtheta(:,2)+320*sqrt21*nu*gtheta(:,3) ...
                    +3*(21-121*sqrt21)*nu*gtheta(:,4) ...
                    +392*(6-sqrt21)*nu*gtheta(:,5))/(1960*nu);
                rc_stage=rc0+(-5*(287*nu-56-(59*nu-8)*sqrt21)*grc(1,:) ...
                    -40*(7-sqrt21)*grc(2,:)+320*sqrt21*nu*grc(3,:) ...
                    +3*(21-121*sqrt21)*nu*grc(4,:) ...
                    +392*(6-sqrt21)*nu*grc(5,:))/(1960*nu);
            case 7
                theta_stage=theta0+(15*(30*nu-8-7*nu*sqrt21)*gtheta(:,1) ...
                    +120*gtheta(:,2)-40*(5+7*sqrt21)*nu*gtheta(:,3) ...
                    +63*(2+3*sqrt21)*nu*gtheta(:,4) ...
                    -14*(49-9*sqrt21)*nu*gtheta(:,5) ...
                    +70*(7+sqrt21)*nu*gtheta(:,6))/(180*nu);
                rc_stage=rc0+(15*(30*nu-8-7*nu*sqrt21)*grc(1,:) ...
                    +120*grc(2,:)-40*(5+7*sqrt21)*nu*grc(3,:) ...
                    +63*(2+3*sqrt21)*nu*grc(4,:) ...
                    -14*(49-9*sqrt21)*nu*grc(5,:) ...
                    +70*(7+sqrt21)*nu*grc(6,:))/(180*nu);
        end
        [dtheta,drc]=rhs_fun(theta_stage,rc_stage);
        gtheta(:,stage)=dt*dtheta(:); grc(stage,:)=dt*drc(:).';
    end
    theta_next=theta0+(9*gtheta(:,1)+64*gtheta(:,3)+49*gtheta(:,5)+ ...
        49*gtheta(:,6)+9*gtheta(:,7))/180;
    rc_next=rc0+(9*grc(1,:)+64*grc(3,:)+49*grc(5,:)+ ...
        49*grc(6,:)+9*grc(7,:))/180;
end

function [dtheta,drc]=rhs_fbc_hardwall(theta,rc,p,env)
    theta=theta(:); N=p.DOF;
    [dthetaInternal,drcInternal]=rhs_closed_ring_internal(theta,p);
    r=reconstruct_ring(theta,rc,p.ell);
    forceContact=contact_forces_fbc(r,p,env.wall);
    qtheta=contact_generalized_force(theta,forceContact,p.ell);
    dtheta=dthetaInternal+p.mu_theta_contact*qtheta/(p.eta*p.ell^2);
    drc=drcInternal+p.mu_rc_contact*sum(forceContact,1)/(N*p.eta);
    drc=drc(:).';
end

function [beta,drc]=rhs_closed_ring_internal(theta,p)
    theta=theta(:); N=p.DOF; eta=p.eta; etaTheta=p.eta_theta;
    ell=p.ell; Gamma=p.Gamma; kappa=p.kappa; F=p.F(:); phi=p.phi(:);
    M=zeros(N,N); V=zeros(N,1);
    Lx=ell*sum(cos(theta)); Ly=ell*sum(sin(theta));
    for i=1:N
        V(i)=V(i)+F(i)*sin(phi(i))/(2*eta*ell);
        im=i-1; if im<1, im=N; end
        ip=i+1; if ip>N, ip=1; end
        dm=mod(theta(im)-theta(i)+pi,2*pi)-pi;
        dp=mod(theta(ip)-theta(i)+pi,2*pi)-pi;
        V(i)=V(i)+kappa*dm/(eta*ell^2)+Gamma*dm^3/(eta*ell^2) ...
            +kappa*dp/(eta*ell^2)+Gamma*dp^3/(eta*ell^2);
        V(i)=V(i)+p.Lagrange_multiplier*(Lx*sin(theta(i))-Ly*cos(theta(i)))*ell;
        M(i,i)=M(i,i)+1/4-etaTheta/(eta*ell^2);
        for j=1:N
            M(i,j)=M(i,j)+(i/N-1/(2*N))*(j-N-1/2)*cos(theta(j)-theta(i));
            if j<=i, M(i,j)=M(i,j)+(i-j)*cos(theta(j)-theta(i)); end
            V(i)=V(i)+(i/N-1/(2*N))*F(j)*sin(theta(j)+phi(j)-theta(i))/(eta*ell);
            if j<=i
                V(i)=V(i)-F(j)*sin(theta(j)+phi(j)-theta(i))/(eta*ell);
            end
        end
    end
    M=-M; beta=M\V; drc=[0 0];
    for i=1:N
        drc=drc+F(i)*[cos(theta(i)+phi(i)),sin(theta(i)+phi(i))]/(N*eta);
    end
end

function Fcontact=contact_forces_fbc(r,p,wall)
    N=size(r,1); Fcontact=zeros(N,2);
    for i=1:N
        rij=r(i,:)-p.obs; dij=vecnorm(rij,2,2)+1e-12;
        gap=dij-(p.a_particle+p.Robs); hit=find(gap<0);
        for j=hit(:).'
            Fcontact(i,:)=Fcontact(i,:)+p.k_obs*(-gap(j))*rij(j,:)/dij(j);
        end
    end
    for i=1:N-1
        for j=i+1:N
            rij=r(i,:)-r(j,:); dij=norm(rij)+1e-12; gap=dij-2*p.a_particle;
            if gap<0
                adjacent=abs(i-j)==1 || abs(i-j)==N-1;
                if adjacent, stiffness=p.k_adjacent; else, stiffness=p.k_self; end
                fij=stiffness*(-gap)*rij/dij;
                Fcontact(i,:)=Fcontact(i,:)+fij;
                Fcontact(j,:)=Fcontact(j,:)-fij;
            end
        end
    end
    for i=1:N
        q1=dot(r(i,:),wall.n1); q2=dot(r(i,:),wall.n2);
        d=[q1-wall.q1min,wall.q1max-q1,q2-wall.q2min,wall.q2max-q2];
        if d(1)<p.a_particle, Fcontact(i,:)=Fcontact(i,:)+p.k_wall*(p.a_particle-d(1))*wall.n1; end
        if d(2)<p.a_particle, Fcontact(i,:)=Fcontact(i,:)-p.k_wall*(p.a_particle-d(2))*wall.n1; end
        if d(3)<p.a_particle, Fcontact(i,:)=Fcontact(i,:)+p.k_wall*(p.a_particle-d(3))*wall.n2; end
        if d(4)<p.a_particle, Fcontact(i,:)=Fcontact(i,:)-p.k_wall*(p.a_particle-d(4))*wall.n2; end
    end
end

function qtheta=contact_generalized_force(theta,Fcontact,ell)
    theta=theta(:); N=numel(theta); qtheta=zeros(N,1);
    for j=1:N
        de=[-sin(theta(j)),cos(theta(j))];
        for i=1:N
            coeff=j/N;
            if j<=i, coeff=coeff+1; end
            if j==i, coeff=coeff-1/2; end
            qtheta(j)=qtheta(j)+dot(Fcontact(i,:),ell*coeff*de);
        end
    end
end

function r=reconstruct_ring(theta,rc,ell)
    theta=theta(:); N=numel(theta); r=zeros(N,2);
    for i=1:N
        r(i,:)=rc-ell/2*[cos(theta(i)),sin(theta(i))];
        for j=1:N
            r(i,:)=r(i,:)+(j/N)*ell*[cos(theta(j)),sin(theta(j))];
            if j<=i, r(i,:)=r(i,:)+ell*[cos(theta(j)),sin(theta(j))]; end
        end
    end
end

function [visited,firstStep,nNew] = update_obstacle_visits( ...
    theta,rc,p,shell,visited,firstStep,stepNow)
    r = reconstruct_ring(theta,rc,p.ell);
    minDist2 = inf(p.Nobs,1);
    for i = 1:size(r,1)
        d = r(i,:)-p.obs;
        minDist2 = min(minDist2,sum(d.^2,2));
    end
    hit = minDist2 <= (p.a_particle+p.Robs+shell)^2;
    newly = hit & ~visited;
    nNew = nnz(newly);
    visited = visited | hit;
    firstStep(newly) = stepNow;
end

function F = boundary_flow_metrics(P,steps,env,cfg)
    referenceVertices = env.hull;

    P=movmean(P,max(1,cfg.edgePhaseSmoothingSamples),1);
    [~,boundaryDistance,perimeter]=project_to_polygon_boundary( ...
        P,referenceVertices);

    center=mean(referenceVertices,1);
    phase=unwrap(atan2(P(:,2)-center(2),P(:,1)-center(1)));
    if numel(phase)<2
        dphase=zeros(0,1);
        phaseUnwrapped=phase;
    else
        dphase=diff(phase);
        phaseDeadband=2*pi*cfg.boundaryStepDeadbandA*env.a_lat/ ...
            max(perimeter,eps);
        dphase(abs(dphase)<phaseDeadband)=0;
        phaseUnwrapped=[phase(1);phase(1)+cumsum(dphase)];
    end

    sUnwrapped=phaseUnwrapped*perimeter/(2*pi);
    sBoundary=mod(sUnwrapped,perimeter);
    netLaps=0;
    if numel(phaseUnwrapped)>=2
        netLaps=(phaseUnwrapped(end)-phaseUnwrapped(1))/(2*pi);
    end
    coherence=abs(sum(dphase))/(sum(abs(dphase))+eps);
    direction=sign(netLaps);
    if direction==0
        completedLaps=0;
    else
        progress=direction*(sUnwrapped-sUnwrapped(1));
        completedLaps=max(0,floor(max(progress)/perimeter+1e-12));
    end

    F=struct();
    F.s_boundary=sBoundary;
    F.s_unwrapped=sUnwrapped;
    F.boundary_distance=boundaryDistance;
    F.perimeter=perimeter;
    F.reference_vertices=referenceVertices;
    F.edge_residence_fraction=mean( ...
        boundaryDistance<=cfg.edgeBandA*env.a_lat);
    F.net_boundary_laps=netLaps;
    F.completed_laps=completedLaps;
    F.directional_coherence=coherence;
    F.steps=steps(:);
end

function [s,dmin,perimeter] = project_to_polygon_boundary(P,V)
    signedArea=0.5*sum(V(:,1).*V([2:end 1],2)-V([2:end 1],1).*V(:,2));
    if signedArea<0, V=flipud(V); end
    Vnext=V([2:end 1],:);
    segment=Vnext-V;
    segmentLength=vecnorm(segment,2,2);
    cumulative=[0;cumsum(segmentLength)];
    perimeter=cumulative(end);
    n=size(P,1);
    bestDistance2=inf(n,1); s=zeros(n,1);
    for edge=1:size(V,1)
        e=segment(edge,:);
        t=((P-V(edge,:))*e.')/max(sum(e.^2),eps);
        t=max(0,min(1,t));
        projection=V(edge,:)+t.*e;
        distance2=sum((P-projection).^2,2);
        take=distance2<bestDistance2;
        bestDistance2(take)=distance2(take);
        s(take)=cumulative(edge)+t(take)*segmentLength(edge);
    end
    dmin=sqrt(bestDistance2);
end
