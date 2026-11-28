function rk_system_1storder
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize given parameters and interval
    a = 0;                      % Initial value of x
    b = 1;                      % Final value of x
    alpha1 = 1;                 % Initial condition u1(0) = 1
    alpha2 = 1;                 % Initial condition u2(0) = 1
    h = 0.1;                    % Step size
    n = (b - a) / h;            % Total number of steps
    x = linspace(a, b, n + 1);  % Generate equally spaced points from a to b
    u1(1) = alpha1;             % Assign initial value to u1
    u2(1) = alpha2;             % Assign initial value to u2

    % Step 2: 4th-Order Runge-Kutta (RK4) loop for System of ODEs
    for i = 1:n
        % Calculate 1st slopes (k1 for u1, p1 for u2)
        k1 = h * f1(x(i), u1(i), u2(i));
        p1 = h * f2(x(i), u1(i), u2(i));
        
        % Calculate 2nd slopes (k2 for u1, p2 for u2)
        k2 = h * f1(x(i) + h/2, u1(i) + k1/2, u2(i) + p1/2);
        p2 = h * f2(x(i) + h/2, u1(i) + k1/2, u2(i) + p1/2);
        
        % Calculate 3rd slopes (k3 for u1, p3 for u2)
        k3 = h * f1(x(i) + h/2, u1(i) + k2/2, u2(i) + p2/2);
        p3 = h * f2(x(i) + h/2, u1(i) + k2/2, u2(i) + p2/2);
        
        % Calculate 4th slopes (k4 for u1, p4 for u2)
        k4 = h * f1(x(i) + h, u1(i) + k3, u2(i) + p3);
        p4 = h * f2(x(i) + h, u1(i) + k3, u2(i) + p3);
        
        % Update next values of u1 and u2 using weighted average
        u1(i+1) = u1(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;
        u2(i+1) = u2(i) + (p1 + 2*p2 + 2*p3 + p4) / 6;
    end

    % Step 3: Calculate Exact Solutions (eu1 and eu2)
    eu1 = (1/3)*exp(5*x) - (1/3)*exp(-x) + exp(2*x);
    eu2 = (1/3)*exp(5*x) + (2/3)*exp(-x) + (x.^2).*exp(2*x);

    % Step 4: Plot Approximate vs Exact Solutions for both u1 and u2
    plot(x, u1, '-r', 'LineWidth', 1.5);   % Red solid line for approximate u1
    hold on;
    stem(x, eu1, '*r', 'MarkerSize', 7);   % Red discrete stems for exact u1
    plot(x, u2, '-k', 'LineWidth', 1.5);   % Black solid line for approximate u2
    stem(x, eu2, '*k', 'MarkerSize', 7);   % Black discrete stems for exact u2
    
    legend('Approx u1', 'Exact u1', 'Approx u2', 'Exact u2', 'Location', 'northwest');
    xlabel('x');
    ylabel('u_1(x), u_2(x)');
    title('RK4 Solution of System of 1st-Order ODEs');
    grid on;
    hold off;

    % Step 5: Display results in a formatted table
    fprintf('      x           u1            u2            eu1           eu2\n');
    fprintf('---------------------------------------------------------------------\n');
    for i = 1:n+1
        fprintf('%11.5f   %11.5f   %11.5f   %11.5f   %11.5f\n', x(i), u1(i), u2(i), eu1(i), eu2(i));
    end
end

% Sub-function 1: Defines du1/dx = f1(x, u1, u2)
function z1 = f1(x, u1, u2)
    z1 = 3*u1 + 2*u2 - (2*x^2 + 1)*exp(2*x);
end

% Sub-function 2: Defines du2/dx = f2(x, u1, u2)
function z2 = f2(x, u1, u2)
    z2 = 4*u1 + u2 + (x^2 + 2*x - 4)*exp(2*x);
end