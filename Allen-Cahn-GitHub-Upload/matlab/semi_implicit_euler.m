% Parameters
e = 0.01;
a = -2;
b = 4;
tau = 0.001;
h = 0.1;
t = 10;

% the values for times for each graph
plots = [0,1,5,10];

% Call for function
B = semiImplicit(e, a, b, tau, h, t, plots);

% initial condition function
function p = u0(x)
    p = (1/2)*(1-tanh(x));
end

function B = semiImplicit(e, a, b, tau, h, t, plots)

    x = a:h:b;
    
    % Number of time steps
    N = t/tau;
    
    % Number of spatial points
    Q = length(x);
    
    % empty matrix for solutions
    B = zeros(N+1, Q);
    
    % adding the initial conditions
    B(1,:) = u0(x);
    
    % Calculate r
    r = (e^2*tau)/(h^2);

    % Creating coefficient matrix
    A = diag((1+2*r)*ones(Q-2,1)) ...
    + diag((-r)*ones(Q-3,1),1) ...
    + diag((-r)*ones(Q-3,1),-1);

    % time loop
    for n = 1:N
        
        % current interior values
        old = B(n,2:Q-1)';
        
        % calculate the rhs
        rhs = (1+tau)*old - tau*(old).^3;
        
        % Including contributions from Dirichlet boundaries
        rhs(1) = rhs(1) + r*u0(a);
        rhs(end) = rhs(end) + r*u0(b);
        
        % solving matrix
        new = A\rhs;
        
        % store values
        B(n+1,2:Q-1) = new';
        
        % Apply Dirichlet boundary conditions
        B(n+1,1) = u0(a);
        B(n+1,Q) = u0(b);
        
    end
    
    figure;
    hold on;
    
    for k = 1:length(plots)
        
        % converting time into row number
        q = round(plots(k)/tau) + 1;
        
        % Plotting each desired time of function
        plot(x,B(q,:), ...
        'DisplayName',sprintf('t = %g',plots(k)));
        
    end
    
    xlabel('x')
    ylabel('u(x,t)')
    title('Allen-Cahn Equation: Semi-Implicit Euler (Dirichlet boundaries)')
    legend('show')
    grid on;
    hold off;
end
