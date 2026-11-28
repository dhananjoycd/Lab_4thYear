function rk_2ndorder_directmethod
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize given parameters and interval
    a = 1;                      % Initial value of x
    b = 2;                      % Final value of x
    alpha1 = 1;                 % Initial condition u(1) = y(1) = 1
    alpha2 = 0;                 % Initial condition u'(1) = y'(1) = 0
    h = 0.1;                    % Step size
    n = (b - a) / h;            % Total number of steps
    x = linspace(a, b, n + 1);  % Generate equally spaced points from a to b
 

    u(1) = alpha1;              % Assign initial value of y(x)
    u1(1) = alpha2;             % Assign initial value of y'(x)

    % Step 2: Direct 4th-Order Runge-Kutta loop for 2nd-Order ODE
    for i = 1:n
        k1 = h * f(x(i), u(i), u1(i));
        k2 = h * f(x(i) + h/2, u(i) + u1(i)*h/2 + h*k1/8, u1(i) + k1/2);
        k3 = h * f(x(i) + h/2, u(i) + u1(i)*h/2 + h*k1/8, u1(i) + k2/2);
        k4 = h * f(x(i) + h, u(i) + u1(i)*h + h*k3/2, u1(i) + k3);
        
        % Update next values of u (y) and u1 (y')
        u(i+1) = u(i) + h * (u1(i) + (k1 + k2 + k3) / 6);
        u1(i+1) = u1(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;
    end

    % Step 3: Calculate Exact Solution (eu)
    eu = (7/4)*x + (1/2)*(x.^3).*log(x) - (3/4)*(x.^3);

    % Step 4: Plot Approximate vs Exact Solution
    plot(x, u, '-b', 'LineWidth', 1.5);   % Blue solid line for RK4 approximation
    hold on;                              % Retain current plot
    stem(x, eu, '*k', 'MarkerSize', 7);   % Black discrete stems for exact solution
    
    legend('Approximate Solution (Direct RK4)', 'Actual Solution (Exact)', 'Location', 'northeast');
    xlabel('x');
    ylabel('y(x)');
    title('Direct RK4 Solution of 2nd-Order ODE');
    grid on;
    hold off;

    % Step 5: Display results in a formatted table
    fprintf('      x          Approximate        Exact           Error\n');
    fprintf('-----------------------------------------------------------------\n');
    for i = 1:n+1
        fprintf('%11.5f    %11.5f    %11.5f    %11.5f\n', x(i), u(i), eu(i), abs(eu(i) - u(i)));
    end
end

% Sub-function defining y'' = f(x, y, y') where u = y and u1 = y'
function z = f(x, u, u1)
    z = (2/x)*u1 - (2*u)/(x^2) + x*log(x);
end