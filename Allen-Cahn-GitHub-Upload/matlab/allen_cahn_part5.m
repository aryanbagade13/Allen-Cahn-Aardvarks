%% Part 5 | A spatially uniform Allen-Cahn solution
% Run this script in MATLAB. It prints convergence and energy diagnostics
% and saves the figure in the project images folder. No toolboxes are required.
% The original reaction is multiplied by lambda to vary its time scale.
a = -2; b = 4; T = 10;
epsilon = 0.01; lambda = 2; c0 = 0.5;
exact = @(t) 1 ./ sqrt(1 + (c0^(-2)-1).*exp(-2*lambda*t));

%% Accuracy over the entire trajectory, including its transient
% The last step is the Section 1 baseline, outside the halving sequence.
steps = [0.05 0.025 0.0125 0.001];
meshes = [0.1 0.05];
errors = zeros(numel(steps),numel(meshes));
for k = 1:numel(meshes)
    for j = 1:numel(steps)
        s = solveAC(a,b,T,epsilon,lambda,exact,meshes(k),steps(j));
        errors(j,k) = max(s.error);
    end
end
order = [NaN; log2(errors(1:2,1)./errors(2:3,1)); NaN];
disp(table(steps(:),errors(:,1),errors(:,2),order, ...
    'VariableNames',{'tau','MaxError_h010','MaxError_h005','Order_h010'}))
assert(all(order(2:3) > 0.95 & order(2:3) < 1.05), ...
    'The observed first-order convergence check failed.');

assert(max(abs(errors(:,1)-errors(:,2)))<1e-8);

%% Coarse time steps and loss of dissipation
h = meshes(1);
coarseSteps = [0.25 0.5 1];
runs = cell(size(coarseSteps));
for k = 1:numel(coarseSteps)
    dt = coarseSteps(k);
    s = solveAC(a,b,T,epsilon,lambda,exact,h,dt);
    runs{k} = s;
    increments = diff(s.energy);
    % Use a tolerance scaled to the initial energy to exclude roundoff.
    tol = 100*eps(max(1,s.energy(1)));
    first = find(increments > tol,1);
    if isempty(first)
        fprintf('tau = %g: no energy rise above %.2g.\n',dt,tol);
    else
        fprintf('tau = %g: first rise t = %g to %g, E = %.8g to %.8g.\n', ...
            dt,s.t(first),s.t(first+1),s.energy(first),s.energy(first+1));
    end
end
fprintf('At t = 2 the tau = 1 midpoint is %.8f; exact %.8f.\n', ...
    runs{3}.mid(3),exact(2));
assert(all(diff(runs{1}.energy) <= 100*eps(max(1,runs{1}.energy(1)))));
assert(runs{2}.energy(4) > runs{2}.energy(3));
assert(runs{3}.mid(3) < 0 && exact(2) > 0);

%% The panels zoom in on the transient and the first energy increase.
fig = figure('Color','w','Units','centimeters','Position',[2 2 18 6.2]);
if exist('theme','file'), theme(fig,'light'); end
tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
teal = [0.04 0.40 0.40]; red = [0.66 0.22 0.12];
dense = linspace(0,3,401);
ax1 = nexttile;
plot(dense,exact(dense),'k-','LineWidth',1.5,'DisplayName','Exact'); hold on
plot(runs{1}.t,runs{1}.mid,'o--','Color',teal,'MarkerSize',3,'DisplayName','\tau = 0.25');
plot(runs{3}.t,runs{3}.mid,'s-','Color',red,'MarkerSize',4,'DisplayName','\tau = 1');
xlim([0 3]); ylim([-0.6 1.4]); xlabel('Time, t'); ylabel('Midpoint value, u(1,t)');
title('(a) Solution'); legend('Location','southwest','Box','off');
ax2 = nexttile;
dense = linspace(1,4,401);
Eexact = @(t) (b-a)*lambda/4*(exact(t).^2-1).^2;
plot(dense,Eexact(dense),'k-','LineWidth',1.5,'DisplayName','Exact'); hold on
plot(runs{1}.t,runs{1}.energy,'o--','Color',teal,'MarkerSize',3,'DisplayName','\tau = 0.25');
plot(runs{2}.t,runs{2}.energy,'s-','Color',red,'MarkerSize',4,'DisplayName','\tau = 0.5');
xlim([1 4]); ylim([0 0.12]); xlabel('Time, t'); ylabel('Energy');
title('(b) Energy'); legend('Location','northeast','Box','off');
set([ax1 ax2],'FontSize',9,'Box','off','TickDir','out');
root = fileparts(fileparts(mfilename('fullpath')));
target = fullfile(root,'images','part5_figure.pdf');
exportgraphics(fig,target,'ContentType','vector','BackgroundColor','white');

function s = solveAC(a,b,T,epsilon,lambda,exact,h,dt)
    M = round((b-a)/h); N = round(T/dt);
    assert(M >= 2 && abs(M*h-(b-a)) < 1e-12 && abs(N*dt-T) < 1e-12);
    r = epsilon^2*dt/h^2;
    e = ones(M-1,1);
    A = spdiags([-r*e (1+2*r)*e -r*e],-1:1,M-1,M-1);
    solver = decomposition(A,'chol');  % reuse this factor at every step
    s.t = (0:N)'*dt;
    s.energy = zeros(N+1,1); s.error = zeros(N+1,1); s.mid = zeros(N+1,1);
    u = exact(0)*ones(M+1,1);
    for n = 1:N+1
        c = exact(s.t(n));
        if n > 1
            v = u(2:end-1);
            rhs = v + dt*lambda*v.*(1-v.^2);
            rhs(1) = rhs(1)+r*c;
            rhs(end) = rhs(end)+r*c;
            u = [c; solver\rhs; c];
        end
        s.error(n) = max(abs(u-c));
        s.mid(n) = u(1+round(M/2));
        % Edge differences for gradients, trapezoid rule for the potential.
        s.energy(n) = epsilon^2/(2*h)*sum(diff(u).^2) ...
                    + lambda*h/4*trapz((u.^2-1).^2);
    end
end
