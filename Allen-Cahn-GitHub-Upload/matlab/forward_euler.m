% Parameters
e = 0.01;
a = -2;
b = 4;
tau = 0.001;
h = 0.1;
t = 10;

% the values for times for each graph
plots = [0,1,5,10];

%call for function
B = f(e, a, b, tau, h, t, plots);

% initial condition function
function p = u0(x)
    p = (1/2)*(1-tanh(x));
end

function B = f(e, a, b, tau, h, t, plots)
    x = a:h:b;
    
    % Number of time steps
    N = t/tau;
    
    % Number of spatial points
    Q = length(x);
    
    % empty matrix for solutions
    B = zeros(N+1, Q);
    
    % adding the initial conditions
    B(1,:) = u0(x);

    for n = 1:N
        
        % from 2 - Q-1 because we are using
        % Dirichlet boundary conditions
        % and they will be set later
        for j = 2:Q-1
            
            % Forward Euler equation
            B(n+1,j) = B(n,j) + tau*(((e^2)*(B(n,j+1) ...
            - 2*B(n,j) + B(n,j-1)))/(h^2) ...
            + B(n,j) - (B(n,j))^3);
            
        end
        
        % Apply the Dirichlet boundary conditions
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
    title('Allen-Cahn Equation: Forward Euler (Dirichlet boundaries)')
    legend('show')
    grid on;
    hold off;
end
