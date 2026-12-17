function [timeResults,spaceResults] = allen_cahn_part4
%% PART 4 - ALLEN CAHN EQUATION
root = fileparts(fileparts(mfilename('fullpath')));
out = fullfile(root,'images');
if ~isfolder(out), mkdir(out); end

%% PARAMETERS
e = 0.01; a = -2; b = 4; T = 10; h = 0.1;

% Time steps to investigate
testingTau = [0.001,0.1,1,10/6,2,2.5];

% Exclude tau = 2.5 from graphs (extremely large energy values)
plotCases = 1:5;

E_FE = cell(length(testingTau),1);
E_SI = cell(length(testingTau),1);
FE_rises = zeros(length(testingTau),1);
SI_rises = zeros(length(testingTau),1);
FE_max = zeros(length(testingTau),1);
SI_max = zeros(length(testingTau),1);

%% 1. TIME STEP INVESTIGATION
for k = 1:length(testingTau)
    tau = testingTau(k);
    B_FE = forwardEuler(e,a,b,tau,h,T);
    B_SI = semiImplicit(e,a,b,tau,h,T);
    E_FE{k} = calculateEnergy(B_FE,e,h);
    E_SI{k} = calculateEnergy(B_SI,e,h);
    FE_rises(k) = countRises(E_FE{k});
    SI_rises(k) = countRises(E_SI{k});
    FE_max(k) = max(abs(B_FE(:)));
    SI_max(k) = max(abs(B_SI(:)));
end

%% 2. ENERGY GRAPHS
fig = figure('Color','w','Units','centimeters','Position',[2 2 18 6.7]);
if exist('theme','file'), theme(fig,'light'); end
tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
colours = [0.02 0.39 0.40; 0.16 0.16 0.16; 0.25 0.20 0.55; ...
           0.68 0.22 0.10; 0.03 0.36 0.64];
styles = {'-','--','-o','-s','--d'};
titles = {'(a) Forward Euler: Energy Dissipation', ...
          '(b) Semi-Implicit: Energy Dissipation'};
series = {E_FE,E_SI};
for panel = 1:2
    ax = nexttile;
    hold(ax,'on')
    for k = plotCases
        tau = testingTau(k);
        energy = series{panel}{k};
        time = (0:length(energy)-1)'*tau;
        plot(ax,time,energy,styles{k},'Color',colours(k,:), ...
            'LineWidth',1.1,'MarkerSize',3.6,'MarkerFaceColor','w', ...
            'DisplayName',sprintf('\\tau = %g',tau));
    end
    set(ax,'FontSize',9,'Box','off','TickDir','out', ...
        'XLim',[0 10],'XTick',0:2:10,'YLim',[0 1.10],'YTick',0:0.2:1)
    xlabel(ax,'Time'); ylabel(ax,'Total Discrete Energy');
    title(ax,titles{panel},'FontSize',9.5);
end
lg = legend(ax,'Location','southoutside','Orientation','horizontal', ...
    'NumColumns',5,'FontSize',8.5,'Box','off');
lg.ItemTokenSize = [18 10];
lg.Layout.Tile = 'south';
exportgraphics(fig,fullfile(out,'part4_energy.pdf'), ...
    'ContentType','vector','BackgroundColor','white');
if nargout > 0
    close(fig)
end


%% 3. TIME STEP RESULTS
timeResults = table(testingTau(:),FE_rises,SI_rises,FE_max,SI_max, ...
    'VariableNames',{'Tau','FE_Increases','SI_Increases', ...
    'FE_MaxU','SI_MaxU'});
disp('TIME STEP RESULTS'); disp(timeResults);

%% 4. SPATIAL STEP INVESTIGATION
testingH = [0.2,0.1,0.05,0.025];
tau = 0.001;
FE_energy = zeros(length(testingH),1);
SI_energy = zeros(length(testingH),1);
FE_h_rises = zeros(length(testingH),1);
SI_h_rises = zeros(length(testingH),1);

for k = 1:length(testingH)
    h = testingH(k);
    B_FE = forwardEuler(e,a,b,tau,h,T);
    B_SI = semiImplicit(e,a,b,tau,h,T);
    E1 = calculateEnergy(B_FE,e,h);
    E2 = calculateEnergy(B_SI,e,h);
    FE_energy(k) = E1(end);
    SI_energy(k) = E2(end);
    FE_h_rises(k) = countRises(E1);
    SI_h_rises(k) = countRises(E2);
end

%% 5. SPATIAL STEP RESULTS
spaceResults = table(testingH(:),FE_energy,SI_energy, ...
    FE_h_rises,SI_h_rises, ...
    'VariableNames',{'h','FE_Energy','SI_Energy', ...
    'FE_Increases','SI_Increases'});
disp('SPACE STEP RESULTS'); disp(spaceResults);
end

%% INITIAL CONDITION
function p = u0(x)
    p = (1/2)*(1-tanh(x));
end

%% FORWARD EULER FUNCTION
function B = forwardEuler(e,a,b,tau,h,T)
    x = a:h:b;
    N = round(T/tau);
    Q = length(x);
    B = zeros(N+1,Q);
    B(1,:) = u0(x);
    for n = 1:N
        for j = 2:Q-1
            B(n+1,j) = B(n,j) + tau*( ...
                e^2*(B(n,j+1)-2*B(n,j)+B(n,j-1))/h^2 ...
                + B(n,j) - B(n,j)^3);
        end
        % Dirichlet boundary conditions
        B(n+1,1) = u0(a);
        B(n+1,Q) = u0(b);
    end
end

%% SEMI-IMPLICIT FUNCTION
function B = semiImplicit(e,a,b,tau,h,T)
    x = a:h:b;
    N = round(T/tau);
    Q = length(x);
    B = zeros(N+1,Q);
    B(1,:) = u0(x);
    r = (e^2*tau)/(h^2);
    A = diag((1+2*r)*ones(Q-2,1)) ...
        + diag(-r*ones(Q-3,1),1) ...
        + diag(-r*ones(Q-3,1),-1);
    for n = 1:N
        old = B(n,2:Q-1)';
        rhs = (1+tau)*old - tau*(old.^3);
        rhs(1) = rhs(1) + r*u0(a);
        rhs(end) = rhs(end) + r*u0(b);
        new = A\rhs;
        B(n+1,2:Q-1) = new';
        B(n+1,1) = u0(a);
        B(n+1,Q) = u0(b);
    end
end

%% ENERGY FUNCTION
function E = calculateEnergy(B,e,h)
    N = size(B,1);
    Q = size(B,2);
    E = zeros(N,1);
    for n = 1:N
        U = B(n,:);
        dudx = diff(U)/h;
        gradientEnergy = (e^2/2)*h*sum(dudx.^2);
        F = (1/4)*(U.^2-1).^2;
        potentialEnergy = h*(0.5*F(1)+sum(F(2:Q-1))+0.5*F(Q));
        E(n) = gradientEnergy + potentialEnergy;
    end
end

%% COUNT ENERGY INCREASES
function riseCount = countRises(E)
    if any(~isfinite(E))
        riseCount = NaN;
        return;
    end
    increments = diff(E);
    tol = 100*eps(max(1,abs(E(1))));
    riseCount = sum(increments > tol);
end
