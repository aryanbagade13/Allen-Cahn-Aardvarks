function [meshStudy,stepStudy,base] = allen_cahn_part3
% Run allen_cahn_part3 from the matlab folder. No toolboxes are required.
% Compare both Euler schemes against the travelling wave at T = 10.
% All output goes to the project's images folder. Variables stay local.
a = -2; b = 4; T = 10; ep = 0.01;
c = 3*ep/sqrt(2);
% Equivalent to (1-tanh(z))/2. This form retains small positive tails.
wave = @(x,t) 1./(1+exp((x-c*t)/(sqrt(2)*ep)));
root = fileparts(fileparts(mfilename('fullpath')));
out = fullfile(root,'images');
if ~isfolder(out), mkdir(out); end
fprintf('Front x = %.10f, 90 to 10 percent width = %.10f\n',...
    c*T,2*sqrt(2)*ep*log(9));

% Columns: h, dt, two nodal errors, two front locations, max gap.
% Start both methods on the same wave with fixed Dirichlet values 1,0.
[base,x0,v0] = runPair(0.1,0.001);
labels = {'h','tau','errFE','errSI','xFE','xSI','gap'};
formatRow = '%.8g %.8g  %.10g %.10g  %.10g %.10g  %.10g\n';
fprintf('h tau errFE errSI xFE xSI gap\n');
fprintf(formatRow,base);
assert(base(7)<0.001 && min(base(3:4))>0.3);

% Refine both variables to keep r fixed and balance the leading errors.
hs = [0.02 0.01 0.005 0.0025];
R = zeros(numel(hs),7);
for k = 1:numel(hs)
    R(k,:) = runPair(hs(k),20*hs(k)^2);
    fprintf(formatRow,R(k,:));
end
meshStudy = array2table(R,'VariableNames',labels);
p = log2(R(1:end-1,3:4)./R(2:end,3:4));
meshStudy.pFE = [NaN;p(:,1)];
meshStudy.pSI = [NaN;p(:,2)];
disp(meshStudy)
assert(all(abs(p(end,:)-2)<0.05));

% Isolate the effect of dt at fixed h. Each dt divides 10 exactly.
dt = [0.0005 0.001 0.002 0.004 0.005 0.008];
S = zeros(numel(dt),7);
for k = 1:numel(dt)
    if k==1
        S(k,:) = R(3,:);
    else
        [S(k,:),x,v] = runPair(0.005,dt(k));
        if k==2, xf = x; vf = v; end
    end
    fprintf(formatRow,S(k,:));
end
stepStudy = array2table(S,'VariableNames',labels);
stepStudy.shiftFE = stepStudy.xFE-c*T;
stepStudy.shiftSI = stepStudy.xSI-c*T;
disp(stepStudy)
assert(all(S(3,5:6)>c*T) && S(4,5)<c*T && S(4,6)>c*T);
assert(all(S(end,5:6)<c*T));

% Reproducible vector figure. Both coarse profiles nearly coincide.
fig = figure('Color','w','Units','centimeters','Position',[2 2 18 6.7]);
if exist('theme','file'), theme(fig,'light'); end
tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
teal = [0.02 0.39 0.4]; rust = [0.68 0.22 0.10];
ax1 = nexttile;
xx = linspace(0.09,0.41,601);
plot(xx,wave(xx,T),'k-','LineWidth',1.6,'DisplayName','Exact'); hold on
plot(x0,v0,'s--','Color',rust,'MarkerSize',5,'LineWidth',1.15,...
    'DisplayName','h = 0.1');
idx = 1:4:numel(xf);
plot(xf,vf,'-','Color',teal,'LineWidth',1.05,'Marker','o',...
    'MarkerIndices',idx,'MarkerSize',4,'DisplayName','h = 0.005');
xlim([0.09 0.41]); ylim([-0.04 1.04]); xticks(0.1:0.1:0.4)
xlabel('Position, x'); ylabel('u(x,10)'); title('(a) Forward Euler');
legend('Location','northeast','Box','off','FontSize',8);
ax2 = nexttile;
yline(0,':','Color',[.35 .35 .35],'HandleVisibility','off'); hold on
plot(1000*dt,1e4*stepStudy.shiftFE,'o-','LineWidth',1.25,...
    'Color',teal,'MarkerSize',4,'DisplayName','Forward');
plot(1000*dt,1e4*stepStudy.shiftSI,'s--','LineWidth',1.25,...
    'Color',rust,'MarkerSize',4,'DisplayName','Semi-implicit');
xlabel('Time step, 10^3\tau'); ylabel('Front error, 10^4 (x_h - cT)');
xlim([0 8.4]); xticks(0:2:8); ylim([-8 4]); title('(b) Front position');
legend('Location','southwest','Box','off','FontSize',8);
set([ax1 ax2],'FontSize',9,'Box','off','TickDir','out')
exportgraphics(fig,fullfile(out,'part3_wave.pdf'),...
    'ContentType','vector','BackgroundColor','white');

    function [row,grid,F] = runPair(h,tau)
        M = round((b-a)/h); N = round(T/tau);
        assert(abs(M*h-(b-a))<1e-12 && abs(N*tau-T)<1e-12)
        grid = linspace(a,b,M+1)';
        r = ep^2*tau/h^2;
        assert(2*r+2*tau<=1,'Forward update may lose monotonicity.');
        F = wave(grid,0); F([1 end]) = [1;0]; I = F;
        one = ones(M-1,1);
        A = spdiags([-r*one (1+2*r)*one -r*one],-1:1,M-1,M-1);
        D = decomposition(A,'chol');
        for n = 1:N
            u = F(2:M);
            F(2:M) = u + tau*u.*(1-u.^2) + r*diff(F,2);
            u = I(2:M);
            rhs = u + tau*u.*(1-u.^2);
            rhs(1) = rhs(1) + r; % left boundary 1, right boundary 0
            I(2:M) = D\rhs;
        end
        assert(all(isfinite([F;I])) && all(diff(F)<=1e-11) && all(diff(I)<=1e-11))
        assert(all([F(1) F(end) I(1) I(end)]==[1 0 1 0]))
        ref = wave(grid,T);
        row = [h,tau,norm(F-ref,inf),norm(I-ref,inf),...
            crossing(grid,F),crossing(grid,I),norm(F-I,inf)];
    end
end

function pos = crossing(x,u)
% Linear interpolation across the only downward crossing of one half.
k = find(u(1:end-1)>0.5 & u(2:end)<=0.5);
assert(isscalar(k))
pos = x(k)+(x(k+1)-x(k))*(u(k)-0.5)/(u(k)-u(k+1));
end
