function anyrk
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize given parameters and interval
    a = 0;                      % Initial value of t
    b = 1;                      % Final value of t
    alpha = 1/3;                % Initial condition y(0) = 1/3
    h = 0.1;                    % Step size
    n = (b - a) / h;            % Total number of steps
    t = linspace(a, b, n + 1);  % Generate equally spaced time points from a to b
    y(1) = alpha;               % Assign initial condition to the first element of y

    % Step 2: 4th-Order Classical Runge-Kutta (RK4) Method loop
    for i = 1:n
        k1 = h * f(t(i), y(i));
        k2 = h * f(t(i) + h/2, y(i) + k1/2);
        k3 = h * f(t(i) + h/2, y(i) + k2/2);
        k4 = h * f(t(i) + h, y(i) + k3);
        
        % Compute next value of y using weighted average of slopes
        y(i+1) = y(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;
    end

    % Step 3: Calculate Exact Solution
    ey = (t.^2) + (1/3) * (exp(-5*t));

    % Step 4: Plot Approximation vs Exact Solution
    plot(t, y, '-b', 'LineWidth', 1.5);   % Plot RK4 approximation with a solid blue line
    hold on;                              % Retain current plot to overlay the next plot
    stem(t, ey, '*r', 'MarkerSize', 7);   % Plot exact solution with red discrete stems
    
    legend('Approximation Solution (RK4)', 'Exact Solution', 'Location', 'northwest');
    xlabel('t');
    ylabel('y(t)');
    title('RK4 Approximation vs Exact Solution');
    grid on;
    hold off;

    % Step 5: Display results in a formatted table
    fprintf('      t         Approximate        Exact          Abs Error\n');
    fprintf('----------------------------------------------------------------\n');
    for i = 1:n+1
        fprintf('%11.5f     %11.5f     %11.5f     %11.5f\n', t(i), y(i), ey(i), abs(ey(i) - y(i)));
    end
end

% Sub-function defining the differential equation dy/dt = f(t, y)
function z = f(t, y)
    z = -5*y + 5*t^2 + 2*t;
end