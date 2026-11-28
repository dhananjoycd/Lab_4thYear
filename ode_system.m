function ode_system
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize given parameters and interval
    a = 1;                      % Initial value of t
    b = 2;                      % Final value of t
    alpha1 = 1;                 % Initial condition u1(1) = y(1) = 1
    alpha2 = 0;                 % Initial condition u2(1) = y'(1) = 0
    h = 0.1;                    % Step size
    n = (b - a) / h;            % Total number of steps
    t = linspace(a, b, n + 1);  % Generate equally spaced points from a to b
    u1(1) = alpha1;             % Assign initial value to u1
    u2(1) = alpha2;             % Assign initial value to u2

    % Step 2: 4th-Order Runge-Kutta (RK4) loop for the 2nd-Order ODE system
    for i = 1:n
        % Calculate 1st slopes (k1 for u1, p1 for u2)
        k1 = h * f1(t(i), u1(i), u2(i));
        p1 = h * f2(t(i), u1(i), u2(i));
        
        % Calculate 2nd slopes (k2 for u1, p2 for u2)
        k2 = h * f1(t(i) + h/2, u1(i) + k1/2, u2(i) + p1/2);
        p2 = h * f2(t(i) + h/2, u1(i) + k1/2, u2(i) + p1/2);
        
        % Calculate 3rd slopes (k3 for u1, p3 for u2)
        k3 = h * f1(t(i) + h/2, u1(i) + k2/2, u2(i) + p2/2);
        p3 = h * f2(t(i) + h/2, u1(i) + k2/2, u2(i) + p2/2);
        
        % Calculate 4th slopes (k4 for u1, p4 for u2)
        k4 = h * f1(t(i) + h, u1(i) + k3, u2(i) + p3);
        p4 = h * f2(t(i) + h, u1(i) + k3, u2(i) + p3);
        
        % Update next values of u1 and u2 using weighted average
        u1(i+1) = u1(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;
        u2(i+1) = u2(i) + (p1 + 2*p2 + 2*p3 + p4) / 6;
    end

    % Step 3: Calculate Exact Solution (eu1)
    eu1 = (7/4)*t + (1/2)*(t.^3).*log(t) - (3/4)*(t.^3);

    % Step 4: Plot Approximate vs Exact Solution
    plot(t, u1, '-b', 'LineWidth', 1.5);   % Blue solid line for RK4 approximation
    hold on;
    stem(t, eu1, '*r', 'MarkerSize', 7);   % Red discrete stems for exact solution
    
    legend('Approximate Solution (RK4)', 'Actual Solution (Exact)', 'Location', 'northeast');
    xlabel('t');
    ylabel('y(t)');
    title('RK4 Solution of 2nd-Order ODE (Euler-Cauchy Equation)');
    grid on;
    hold off;

    % Step 5: Display results in a formatted table
    fprintf('      t         Approximate        Exact            Error\n');
    fprintf('-----------------------------------------------------------------\n');
    for i = 1:n+1
        fprintf('%11.5f     %11.5f     %11.5f     %11.5f\n', t(i), u1(i), eu1(i), abs(eu1(i) - u1(i)));
    end
end

% Sub-function 1: Defines du1/dt = u2
function z1 = f1(t, u1, u2)
    z1 = u2;
end

% Sub-function 2: Defines du2/dt = (2/t)*u2 - (2/t^2)*u1 + t*ln(t)
function z2 = f2(t, u1, u2)
    z2 = (2/t)*u2 - (2/(t^2))*u1 + t*log(t);
end