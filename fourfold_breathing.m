% Model parameters and integration settings.
p = struct();
p.N = 32;
p.eta = 10;
p.eta_theta = 10;
p.ell = 1;
p.kappa = 1;
p.gamma = 0.5;
p.closure_multiplier = 2;
p.F = 0.6*ones(p.N,1);
p.phi = [0, pi/8, pi/4, 3*pi/8, ...
    pi/2, 3*pi/8, pi/4, pi/8, ...
    0, pi/8, pi/4, 3*pi/8, ...
    pi/2, 3*pi/8, pi/4, pi/8, ...
    0, pi/8, pi/4, 3*pi/8, ...
    pi/2, 3*pi/8, pi/4, pi/8, ...
    0, pi/8, pi/4, 3*pi/8, ...
    pi/2, 3*pi/8, pi/4, pi/8].';
theta0 = [1.309, 1.878, 1.503, 0.665, ...
    -0.13, -0.361, 0.436, 1.722, ...
    2.888, 3.455, 3.08, 2.243, ...
    1.446, 1.209, 1.997, 3.282, ...
    4.452, 5.029, 4.664, 3.831, ...
    3.035, 2.792, 3.574, 4.854, ...
    6.025, 6.604, 6.238, 5.404, ...
    4.607, 4.365, 5.148, 6.428].';
dt = 0.01;
duration_over_tau = 38.621;
plot_output = true;
plot_stride = 15;
tau = p.eta*p.ell^2/p.kappa;
output_folder = fullfile(fileparts(mfilename('fullpath')),mfilename);
if ~isfolder(output_folder), mkdir(output_folder); end
num_steps = ceil(duration_over_tau*tau/dt)+1;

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

save(fullfile(output_folder,'trajectory.mat'), ...
    'p','theta0','dt','tau','time_over_tau','theta_history','segment_center_over_ell','center_over_ell');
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
