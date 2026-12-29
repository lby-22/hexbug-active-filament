% Model parameters and integration settings.
p = struct();
p.N = 16;
p.eta = 10;
p.eta_theta = 10;
p.ell = 1;
p.kappa = 1;
p.gamma = 3;
p.closure_multiplier = 2;
p.F = [0.806638, 0.782374, 0.839991, 0.815813, ...
    0.828260, 0.832613, 0.825099, 0.812355, ...
    0.808259, 0.796895, 0.806464, 0.785182, ...
    0.823644, 0.769751, 0.837809, 0.786363].';
p.n = (1:p.N).';
p.phi0 = pi/4;
p.phiA = pi/4;
p.m = 2;
p.phi = p.phi0 - p.phiA*cos(2*pi*p.m*(p.n-1)/p.N);
theta0 = 2*pi/p.N*(1:p.N).';
dt = 0.01;
num_steps = 127999;
cycle_time_over_tau = [102.398,127.998]; % One breathing cycle for the cosine profile.
phase_pair = [4,12];
cfg = struct();
cfg.spectrum_real_xlim = [0,2];
cfg.spectrum_real_ylim = [-0.15,0.15];
cfg.spectrum_imag_xlim = [0,15];
cfg.spectrum_imag_ylim = [-0.35,0.35];
cfg.spectrum_real_points = 401;
cfg.spectrum_imag_points = 1201;
cfg.spectrum_kappa_ratio_range = [0,15];
cfg.spectrum_points = 1201;
cfg.spectrum_tracking_eigenvalue_weight = 0.05;
cfg.spectrum_fd_step = 1e-5;
cfg.spectrum_complex_tolerance = 1e-8;
plot_output = true;
plot_stride = 15;
tau = p.eta*p.ell^2/p.kappa;
output_folder = fullfile(fileparts(mfilename('fullpath')),mfilename);
if ~isfolder(output_folder), mkdir(output_folder); end

% Seven-stage time integration.
N = p.N;
theta_history = zeros(num_steps,N);
theta_history(1,:) = theta0(:).';
reference_center_history = zeros(num_steps,2);
time = (0:num_steps-1).'*dt;
nu = 1/4;

for it = 1:num_steps-1
    g = zeros(7,N);
    center_increment = zeros(7,2);
    y = zeros(7,N);

    for stage = 1:7
        if stage == 1
            y(1,:) = theta_history(it,:);
        elseif stage == 2
            y(2,:) = y(1,:)+nu*g(1,:);
        elseif stage == 3
            y(3,:) = y(1,:)+((4*nu-1)*g(1,:)+g(2,:))/(8*nu);
        elseif stage == 4
            y(4,:) = y(1,:)+((10*nu-2)*g(1,:)+2*g(2,:) ...
                +8*nu*g(3,:))/(27*nu);
        elseif stage == 5
            y(5,:) = y(1,:)+(-(77*nu-56+(17*nu-8)*sqrt(21))*g(1,:) ...
                -8*(7+sqrt(21))*g(2,:)+48*(7+sqrt(21))*nu*g(3,:) ...
                -3*(21+sqrt(21))*nu*g(4,:))/(392*nu);
        elseif stage == 6
            y(6,:) = y(1,:)+(-5*(287*nu-56-(59*nu-8)*sqrt(21))*g(1,:) ...
                -40*(7-sqrt(21))*g(2,:)+320*sqrt(21)*nu*g(3,:) ...
                +3*(21-121*sqrt(21))*nu*g(4,:) ...
                +392*(6-sqrt(21))*nu*g(5,:))/(1960*nu);
        else
            y(7,:) = y(1,:)+(15*(30*nu-8-7*nu*sqrt(21))*g(1,:) ...
                +120*g(2,:)-40*(5+7*sqrt(21))*nu*g(3,:) ...
                +63*(2+3*sqrt(21))*nu*g(4,:) ...
                -14*(49-9*sqrt(21))*nu*g(5,:) ...
                +70*(7+sqrt(21))*nu*g(6,:))/(180*nu);
        end

        [angular_velocity,center_velocity] = ...
            pbc_motion_velocity(y(stage,:).',p);
        g(stage,:) = (dt*angular_velocity).';
        center_increment(stage,:) = dt*center_velocity;
    end

    theta_history(it+1,:) = theta_history(it,:) ...
        +(9*g(1,:)+64*g(3,:)+49*g(5,:)+49*g(6,:)+9*g(7,:))/180;
    reference_center_history(it+1,:) = reference_center_history(it,:) ...
        +(9*center_increment(1,:)+64*center_increment(3,:) ...
        +49*center_increment(5,:)+49*center_increment(6,:) ...
        +9*center_increment(7,:))/180;
end

% Ring positions and normalized time.
time_over_tau = time/tau;
tangent_x = p.ell*cos(theta_history);
tangent_y = p.ell*sin(theta_history);
weights = (1:p.N).'/p.N;
segment_x = reference_center_history(:,1)+tangent_x*weights+cumsum(tangent_x,2)-tangent_x/2;
segment_y = reference_center_history(:,2)+tangent_y*weights+cumsum(tangent_y,2)-tangent_y/2;
segment_center_over_ell = cat(3,segment_x,segment_y)/p.ell;
center_over_ell = [mean(segment_x,2),mean(segment_y,2)]/p.ell;

% Distance and reduced rate for a fixed opposite pair.
pair_delta = squeeze(segment_center_over_ell(:,phase_pair(1),:) ...
    -segment_center_over_ell(:,phase_pair(2),:));
distance_over_ell = vecnorm(pair_delta,2,2);
distance_rate_tau_over_ell = gradient(distance_over_ell,time_over_tau);

[~,cycle_start] = min(abs(time_over_tau-cycle_time_over_tau(1)));
[~,cycle_end] = min(abs(time_over_tau-cycle_time_over_tau(2)));
assert(cycle_start < cycle_end,'The cycle interval must span at least two samples.');
cycle_ids = cycle_start:cycle_end;
angles = unwrap(theta_history,[],1);

% Shape amplitude over one cycle.
body_angles = angles(cycle_ids(1:end-1),:)-mean(angles(cycle_ids(1:end-1),:),2);
amplitude_rad = (max(body_angles,[],1)-min(body_angles,[],1))/2;

% Projected circular-reference spectrum.
theta=2*pi/p.N*(1:p.N).'; Q=null([ones(1,p.N);-sin(theta).';cos(theta).']);
h=cfg.spectrum_fd_step; J=velocity_jacobian(theta,p,h); Jh=velocity_jacobian(theta,p,h/2);
beta=pbc_motion_velocity(theta,p); shape_beta=Q*Q.'*beta;

ratio=unique([linspace(cfg.spectrum_kappa_ratio_range(1),cfg.spectrum_kappa_ratio_range(2),cfg.spectrum_points), ...
 linspace(cfg.spectrum_real_xlim(1),cfg.spectrum_real_xlim(2),cfg.spectrum_real_points), ...
 linspace(cfg.spectrum_imag_xlim(1),cfg.spectrum_imag_xlim(2),cfg.spectrum_imag_points),1]);
all_lambda=complex(zeros(p.N-3,numel(ratio)));all_vector=complex(zeros(p.N-3,p.N-3,numel(ratio)));
for k=1:numel(ratio)
 local=p;local.kappa=p.kappa*ratio(k); jac=velocity_jacobian(theta,local,h);
 [V,D]=eig(Q.'*jac*Q); V=V./vecnorm(V);all_lambda(:,k)=diag(D);all_vector(:,:,k)=V;
end
[~,seed]=min(abs(ratio-1)); candidates=find(imag(all_lambda(:,seed))>cfg.spectrum_complex_tolerance);
assert(~isempty(candidates),'No positive-frequency branch at the reference stiffness.');
[~,best]=max(real(all_lambda(candidates,seed))); chosen=candidates(best);
[~,partner]=min(abs(all_lambda(:,seed)-conj(all_lambda(chosen,seed))));
pair=complex(nan(2,numel(ratio))); vectors=complex(zeros(p.N-3,2,numel(ratio)));
pair(:,seed)=all_lambda([chosen,partner],seed);vectors(:,:,seed)=all_vector(:,[chosen,partner],seed);
for direction=[1,-1]
 k=seed+direction;
 while k>=1 && k<=numel(ratio)
  prev=k-direction; overlap=abs(vectors(:,:,prev)'*all_vector(:,:,k)).^2;
  distance=abs(pair(:,prev)-all_lambda(:,k).') ./ (1+abs(pair(:,prev)));
  cost=1-overlap+cfg.spectrum_tracking_eigenvalue_weight*distance;
  joint=cost(1,:).'+cost(2,:);joint(1:size(joint,1)+1:end)=Inf;
  [~,idx]=min(joint(:));[a,b]=ind2sub(size(joint),idx);
  pair(:,k)=all_lambda([a,b],k);vectors(:,:,k)=all_vector(:,[a,b],k);k=k+direction;
 end
end
real_branch=mean(real(pair),1)*tau;
crossing=find(real_branch(1:end-1).*real_branch(2:end)<0);
crossing_ratio=zeros(1,numel(crossing));
for j=1:numel(crossing),k=crossing(j);crossing_ratio(j)=interp1(real_branch(k:k+1),ratio(k:k+1),0);end
complex_pair=max(abs(imag(pair)),[],1)>cfg.spectrum_complex_tolerance;
merge=find(complex_pair(1:end-1) & ~complex_pair(2:end));
display_pair=pair*tau;display_pair=real(display_pair)+1i*imag(display_pair).*(abs(imag(pair))>cfg.spectrum_complex_tolerance);
sorted_real=sort(real(all_lambda),'descend');tracked_real=sort(real(pair),'descend');
leading_error=max(abs(sorted_real(1:2,:)-tracked_real),[],'all')*tau;
assert(leading_error<1e-7,'The tracked pair is no longer the leading pair.');
checks=struct('shape_reference_velocity_rms_tau',sqrt(mean(shape_beta.^2))*tau, ...
 'reference_is_equilibrium',norm(shape_beta)<1e-9,'physical_subspace_dimension',size(Q,2), ...
 'jacobian_half_step_relative_error',norm(J-Jh,'fro')/max(norm(Jh,'fro'),eps), ...
 'rigid_rotation_jacobian_relative_error',norm(J*ones(p.N,1))/max(norm(J,'fro'),eps), ...
 'nonlinear_bending_included',true,'full_mobility_derivative_included',true, ...
 'hopf_threshold_claimed',false,'highlight_selection','Leading conjugate pair at the reference stiffness', ...
 'highlight_leading_pair_max_error_tau',leading_error,'zero_crossing_kappa_ratio',crossing_ratio, ...
 'complex_to_real_bracket_kappa_ratio',[ratio(merge).',ratio(merge+1).'], ...
 'real_xlim',cfg.spectrum_real_xlim,'real_ylim',cfg.spectrum_real_ylim, ...
 'imag_xlim',cfg.spectrum_imag_xlim,'imag_ylim',cfg.spectrum_imag_ylim, ...
 'real_zero_at_axis_center',true,'actual_scan_points',numel(ratio));
assert(checks.jacobian_half_step_relative_error<1e-7);
spectrum=struct('kappa_ratio',ratio,'lambda_tau',all_lambda*tau,'highlight_plus_tau',display_pair(1,:), ...
 'highlight_minus_tau',display_pair(2,:),'Q',Q,'theta_reference',theta,'checks',checks, ...
 'tau_reference',tau,'kappa_reference',p.kappa,'seed_ratio',ratio(seed));

save(fullfile(output_folder,'trajectory.mat'), ...
    'p','theta0','dt','tau','time_over_tau','theta_history','segment_center_over_ell','center_over_ell', ...
    'cycle_ids','phase_pair','distance_over_ell','distance_rate_tau_over_ell','amplitude_rad','spectrum');
plot_names = char('particles.svg','centroid.svg');

% Laboratory-frame trajectory plots.
if plot_output
    for kind = 1:size(plot_names,1)
        if kind == 1
            xy = segment_center_over_ell;
        else
            xy = reshape(center_over_ell,[],1,2);
        end
        [samples,curves,~] = size(xy);
        ids = unique([1:plot_stride:samples,samples]);
        f = figure('Visible','off','Color','w');
        ax = axes(f); hold(ax,'on'); colororder(ax,lines(curves));
        for n = 1:curves
            plot(ax,xy(ids,n,1),xy(ids,n,2),'LineWidth',0.65);
        end
        axis(ax,'equal'); axis(ax,'off');
        lo = [min(xy(:,:,1),[],'all'),min(xy(:,:,2),[],'all')];
        hi = [max(xy(:,:,1),[],'all'),max(xy(:,:,2),[],'all')];
        y_bar = lo(2)-0.07*max([hi-lo,1]);
        plot(ax,lo(1)+[0,1],[y_bar,y_bar],'k-','LineWidth',0.8);
        text(ax,lo(1)+0.5,y_bar,'$\ell$','Interpreter','latex', ...
            'FontSize',9,'HorizontalAlignment','center','VerticalAlignment','top');
        saveas(f,fullfile(output_folder,strtrim(plot_names(kind,:))),'svg'); close(f);
    end
end

if plot_output
    f = figure('Visible','off','Color','w'); ax = axes(f,'Box','on','TickDir','in','FontName','Times New Roman','FontSize',9,'LineWidth',0.6);
    plot(ax,1:p.N,amplitude_rad,'ko-','LineWidth',0.7,'MarkerFaceColor','k','MarkerSize',4);
    xticks(ax,1:p.N); xlabel(ax,'Index'); ylabel(ax,'$A_n$ (rad)','Interpreter','latex');
    saveas(f,fullfile(output_folder,'amplitude.svg'),'svg'); close(f);
end

if plot_output
    f = figure('Visible','off','Color','w'); ax = axes(f,'Box','on','TickDir','in','FontName','Times New Roman','FontSize',9,'LineWidth',0.6);
    hold(ax,'on'); ids = 1:cycle_end;
    plot(ax,distance_over_ell(ids),distance_rate_tau_over_ell(ids), ...
        'Color',[0.65,0.65,0.65],'LineWidth',0.65);
    plot(ax,distance_over_ell(cycle_ids),distance_rate_tau_over_ell(cycle_ids),'k-','LineWidth',0.8);
    plot(ax,distance_over_ell(1),distance_rate_tau_over_ell(1),'ko','MarkerFaceColor','k','MarkerSize',4);
    xlabel(ax,'$d/\ell$','Interpreter','latex');
    ylabel(ax,'$\dot{d}\tau/\ell$','Interpreter','latex');
    saveas(f,fullfile(output_folder,'phase.svg'),'svg'); close(f);

    for component = 1:2
        f = figure('Visible','off','Color','w'); ax = axes(f,'Box','on','TickDir','in','FontName','Times New Roman','FontSize',9,'LineWidth',0.6);
        hold(ax,'on');
        if component == 1
            part = @real; xl = cfg.spectrum_real_xlim; yl = cfg.spectrum_real_ylim;
            y_symbol = '$\mathrm{Re}(\lambda)$'; name = 'real_eigenvalues.svg';
        else
            part = @imag; xl = cfg.spectrum_imag_xlim; yl = cfg.spectrum_imag_ylim;
            y_symbol = '$\mathrm{Im}(\lambda)$'; name = 'imaginary_eigenvalues.svg';
        end
        plot(ax,ratio,part(spectrum.lambda_tau).','Color',[0.7,0.7,0.7],'LineWidth',0.55);
        plot(ax,ratio,part([spectrum.highlight_plus_tau;spectrum.highlight_minus_tau]).', ...
            'Color',[0,0.29,0.7],'LineWidth',0.85);
        yline(ax,0,'-','Color',[0.55,0.55,0.55],'LineWidth',0.55);
        for k = crossing_ratio, xline(ax,k,'--','Color',[0.4,0.4,0.4],'LineWidth',0.65); end
        xlim(ax,xl); ylim(ax,yl);
        xlabel(ax,'$\kappa/\kappa_0$','Interpreter','latex'); ylabel(ax,y_symbol,'Interpreter','latex');
        saveas(f,fullfile(output_folder,name),'svg'); close(f);
    end
end

% Closed-chain mobility and propulsion.
function [beta,center_velocity] = pbc_motion_velocity(theta,p)
N = p.N;
index = (1:N).';
row_factor = index/N-1/(2*N);
column_factor = index.'-N-1/2;
lower_mask = double(index.' <= index);
index_difference = index-index.';

angle_difference = theta.'-theta;
cosine_difference = cos(angle_difference);
M = (1/4-p.eta_theta/(p.eta*p.ell^2))*eye(N) ...
    +cosine_difference.*(row_factor*column_factor ...
    +index_difference.*lower_mask);

left = theta([N,1:N-1])-theta;
left_difference = atan2(sin(left),cos(left));
right = theta([2:N,1])-theta;
right_difference = atan2(sin(right),cos(right));
V = p.F.*sin(p.phi)/(2*p.eta*p.ell) ...
    +p.kappa*(left_difference+right_difference)/(p.eta*p.ell^2) ...
    +p.gamma*(left_difference.^3+right_difference.^3)/(p.eta*p.ell^2);

closure_x = p.ell*sum(cos(theta));
closure_y = p.ell*sum(sin(theta));
V = V+p.closure_multiplier ...
    *(closure_x*sin(theta)-closure_y*cos(theta))*p.ell;

active_angle = theta.'+p.phi.'-theta;
active_sine = sin(active_angle);
V = V+row_factor.*(active_sine*p.F)/(p.eta*p.ell) ...
    -sum(bsxfun(@times,active_sine.*lower_mask,p.F.'),2) ...
    /(p.eta*p.ell);

beta = (-M)\V;
if any(~isfinite(beta))
    error('The PBC angular-velocity solve produced a non-finite value.');
end
active_direction = theta+p.phi;
center_velocity = sum(bsxfun(@times,p.F, ...
    [cos(active_direction),sin(active_direction)]),1)/(N*p.eta);
end

% Central-difference Jacobian.
function J=velocity_jacobian(theta,p,h)
J=zeros(p.N);for n=1:p.N,e=zeros(p.N,1);e(n)=h;
 J(:,n)=(pbc_motion_velocity(theta+e,p)-pbc_motion_velocity(theta-e,p))/(2*h);end
end
