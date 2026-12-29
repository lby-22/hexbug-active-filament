% Model parameters and integration settings.
p = struct();
p.N = 8;
p.eta = 1;
p.eta_theta = 1;
p.ell = 1;
p.kappa = 1;
p.gamma = 1;
p.F = [5, 2.5, 1.5, 0.5, ...
    -0.5, -1.5, -2.5, 5].';
p.phi = [0, 0, 0, 0, ...
    0, 0, 0, 0].';
theta0 = [-0.026, 0.069, -0.157, -0.062, ...
    0.062, 0.157, -0.069, 0.026].';
dt = 0.01;
num_steps = 9001;
cycle_time_over_tau = [61.36, 71.89];
plot_output = true;
plot_stride = 4;
tau = p.eta*p.ell^2/p.kappa;
output_folder = fullfile(fileparts(mfilename('fullpath')),mfilename);
if ~isfolder(output_folder), mkdir(output_folder); end

% Seven-stage time integration.
N = p.N;
theta_history = zeros(num_steps, N);
theta_history(1,:) = theta0(:).';
first_joint_history = zeros(num_steps, 2);
time = (0:num_steps-1).'*dt;
nu = 1/4;

for it = 1:num_steps-1
    g = zeros(7, N);
    position_increment = zeros(7, 2);
    y = zeros(7, N);

    for stage = 1:7
        if stage == 1
            y(1,:) = theta_history(it,:);
        elseif stage == 2
            y(2,:) = y(1,:) + nu*g(1,:);
        elseif stage == 3
            y(3,:) = y(1,:) + ((4*nu-1)*g(1,:) + g(2,:))/(8*nu);
        elseif stage == 4
            y(4,:) = y(1,:) + ((10*nu-2)*g(1,:) + 2*g(2,:) + 8*nu*g(3,:))/(27*nu);
        elseif stage == 5
            y(5,:) = y(1,:) + (-(77*nu-56+(17*nu-8)*sqrt(21))*g(1,:) ...
                -8*(7+sqrt(21))*g(2,:) + 48*(7+sqrt(21))*nu*g(3,:) ...
                -3*(21+sqrt(21))*nu*g(4,:))/(392*nu);
        elseif stage == 6
            y(6,:) = y(1,:) + (-5*(287*nu-56-(59*nu-8)*sqrt(21))*g(1,:) ...
                -40*(7-sqrt(21))*g(2,:) + 320*sqrt(21)*nu*g(3,:) ...
                +3*(21-121*sqrt(21))*nu*g(4,:) ...
                +392*(6-sqrt(21))*nu*g(5,:))/(1960*nu);
        else
            y(7,:) = y(1,:) + (15*(30*nu-8-7*nu*sqrt(21))*g(1,:) ...
                +120*g(2,:) -40*(5+7*sqrt(21))*nu*g(3,:) ...
                +63*(2+3*sqrt(21))*nu*g(4,:) ...
                -14*(49-9*sqrt(21))*nu*g(5,:) ...
                +70*(7+sqrt(21))*nu*g(6,:))/(180*nu);
        end

        [beta, first_joint_velocity] = obc_motion_velocity(y(stage,:).', p);
        g(stage,:) = (dt*beta).';
        position_increment(stage,:) = dt*first_joint_velocity;
    end

    theta_history(it+1,:) = theta_history(it,:) ...
        + (9*g(1,:) + 64*g(3,:) + 49*g(5,:) + 49*g(6,:) + 9*g(7,:))/180;
    first_joint_history(it+1,:) = first_joint_history(it,:) ...
        + (9*position_increment(1,:) + 64*position_increment(3,:) ...
        + 49*position_increment(5,:) + 49*position_increment(6,:) ...
        + 9*position_increment(7,:))/180;
end

% Chain positions and normalized time.
time_over_tau = time/tau;
joint_x = first_joint_history(:,1) + [zeros(num_steps,1),cumsum(p.ell*cos(theta_history),2)];
joint_y = first_joint_history(:,2) + [zeros(num_steps,1),cumsum(p.ell*sin(theta_history),2)];
segment_x = (joint_x(:,1:end-1)+joint_x(:,2:end))/2;
segment_y = (joint_y(:,1:end-1)+joint_y(:,2:end))/2;
segment_center_over_ell = cat(3,segment_x,segment_y)/p.ell;
center_over_ell = [mean(segment_x,2),mean(segment_y,2)]/p.ell;
first_joint_over_ell = first_joint_history/p.ell;

% Phase coordinates and steady interval.

[~,cycle_start] = min(abs(time_over_tau-cycle_time_over_tau(1)));
[~,cycle_end] = min(abs(time_over_tau-cycle_time_over_tau(2)));
assert(cycle_start < cycle_end,'The cycle interval must span at least two samples.');
cycle_ids = cycle_start:cycle_end;
ids = 1:cycle_end;
angles = unwrap(theta_history,[],1);
phase = struct('x',mean(angles(ids,1:8),2),'y',angles(ids,8)-angles(ids,1), ...
    'x_label','$\frac{1}{8}\sum_{n=1}^{8}\theta_n$','y_label','$\theta_8-\theta_1$');

% Shape amplitude over one cycle.
body_angles = angles(cycle_ids(1:end-1),:)-mean(angles(cycle_ids(1:end-1),:),2);
amplitude_rad = (max(body_angles,[],1)-min(body_angles,[],1))/2;

save(fullfile(output_folder,'trajectory.mat'), ...
    'p','theta0','dt','tau','time_over_tau','theta_history','first_joint_over_ell', ...
    'segment_center_over_ell','center_over_ell','phase','cycle_ids','amplitude_rad');
plot_names = 'particles.svg';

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
    hold(ax,'on');
    plot(ax,phase.x,phase.y,'Color',[0.65,0.65,0.65],'LineWidth',0.65);
    plot(ax,phase.x(cycle_ids),phase.y(cycle_ids),'k-','LineWidth',0.8);
    plot(ax,phase.x(1),phase.y(1),'ko','MarkerFaceColor','k','MarkerSize',4);
    xlabel(ax,phase.x_label,'Interpreter','latex'); ylabel(ax,phase.y_label,'Interpreter','latex');
    axis(ax,'tight');
    for is_x = [true,false]
        if is_x, limits = xlim(ax); else, limits = ylim(ax); end
        unit = pi/2^ceil(log2(4*pi/diff(limits)));
        ticks = (ceil(limits(1)/unit):floor(limits(2)/unit))*unit;
        labels = cell(size(ticks));
        for k = 1:numel(ticks)
            [a,b] = rat(ticks(k)/pi,1e-12);
            numerator = [num2str(a),'\pi'];
            if a == 1, numerator = '\pi'; elseif a == -1, numerator = '-\pi'; end
            if a == 0, labels{k} = '$0$';
            elseif b == 1, labels{k} = ['$' numerator '$'];
            else, labels{k} = ['$' numerator '/' num2str(b) '$']; end
        end
        if is_x, xticks(ax,ticks); xticklabels(ax,labels);
        else, yticks(ax,ticks); yticklabels(ax,labels); end
    end
    ax.TickLabelInterpreter = 'latex';
    saveas(f,fullfile(output_folder,'phase.svg'),'svg'); close(f);
end

if plot_output
    f = figure('Visible','off','Color','w'); ax = axes(f,'Box','on','TickDir','in','FontName','Times New Roman','FontSize',9,'LineWidth',0.6);
    plot(ax,1:p.N,amplitude_rad,'ko-','LineWidth',0.7,'MarkerFaceColor','k','MarkerSize',4);
    xticks(ax,1:p.N); xlabel(ax,'Index'); ylabel(ax,'$A_n$ (rad)','Interpreter','latex');
    saveas(f,fullfile(output_folder,'amplitude.svg'),'svg'); close(f);
end

% Open-chain mobility and propulsion.
function [beta, first_joint_velocity] = obc_motion_velocity(theta, p)
N = p.N;
M = zeros(N, N);
V = zeros(N, 1);

for i = 1:N
    V(i) = V(i) + p.F(i)*sin(p.phi(i))/(2*p.eta*p.ell);

    if i > 1
        dtheta = theta(i-1)-theta(i);
        V(i) = V(i) + p.kappa*dtheta/(p.eta*p.ell^2) ...
            + p.gamma*dtheta^3/(p.eta*p.ell^2);
    end
    if i < N
        dtheta = theta(i+1)-theta(i);
        V(i) = V(i) + p.kappa*dtheta/(p.eta*p.ell^2) ...
            + p.gamma*dtheta^3/(p.eta*p.ell^2);
    end

    M(i,i) = M(i,i) + 1/4-p.eta_theta/(p.eta*p.ell^2);

    for j = 1:N
        M(i,j) = M(i,j) + (i/N-1/(2*N))*(j-N-1/2) ...
            * cos(theta(j)-theta(i));
        if j <= i
            M(i,j) = M(i,j) + (i-j)*cos(theta(j)-theta(i));
        end

        V(i) = V(i) + (i/N-1/(2*N))*p.F(j)/(p.eta*p.ell) ...
            * sin(theta(j)+p.phi(j)-theta(i));
        if j <= i
            V(i) = V(i) - p.F(j)/(p.eta*p.ell) ...
                * sin(theta(j)+p.phi(j)-theta(i));
        end
    end
end

beta = (-M)\V;
if any(~isfinite(beta))
    error('Non-finite angular velocity.');
end

first_joint_velocity = zeros(1,2);
for i = 1:N
    propulsion_angle = theta(i)+p.phi(i);
    tangent = [cos(propulsion_angle), sin(propulsion_angle)];
    normal = [-sin(propulsion_angle), cos(propulsion_angle)];
    first_joint_velocity = first_joint_velocity ...
        + p.F(i)/(N*p.eta)*tangent ...
        - (N-i+1/2)*p.ell/N*normal*beta(i);
end
end
