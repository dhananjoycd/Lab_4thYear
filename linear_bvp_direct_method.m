function linear_bvp_direct_method
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize boundary interval, step size, and boundary conditions
    a = 0;                      % Left boundary point (x = 0)
    b = 2;                      % Right boundary point (x = 2)
    h = 0.1;                    % Step size
    n = (b - a) / h;            % Total number of steps
    x = linspace(a, b, n + 1);  % Generate equally spaced grid points from a to b
    alpha = 0;                  % Boundary condition at left: y(0) = 0
    beta = -4;                  % Boundary condition at right: y(2) = -4

    % Step 2: Set initial conditions for two IVPs (u for non-homogeneous, v for homogeneous)
    u(1) = alpha;               % u(0) = alpha = 0
    u1(1) = 0;                  % u'(0) = 0
    v(1) = 0;                   % v(0) = 0
    v1(1) = 1;                  % v'(0) = 1

    % Step 3: Solve both IVPs simultaneously using Direct 4th-Order Runge-Kutta Method
    for i = 1:n
        % RK4 slopes for non-homogeneous IVP (u)
        k1 = h * f(x(i), u(i), u1(i));
        k2 = h * f(x(i) + h/2, u(i) + u1(i)*h/2 + h*k1/8, u1(i) + k1/2);
        k3 = h * f(x(i) + h/2, u(i) + u1(i)*h/2 + h*k1/8, u1(i) + k2/2);
        k4 = h * f(x(i) + h, u(i) + u1(i)*h + h*k3/2, u1(i) + k3);
        
        u(i+1) = u(i) + h * (u1(i) + (k1 + k2 + k3) / 6);
        u1(i+1) = u1(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;

        % RK4 slopes for homogeneous IVP (v)
        p1 = h * g(x(i), v(i), v1(i));
        p2 = h * g(x(i) + h/2, v(i) + v1(i)*h/2 + h*p1/8, v1(i) + p1/2);
        p3 = h * g(x(i) + h/2, v(i) + v1(i)*h/2 + h*p1/8, v1(i) + p2/2);
        p4 = h * g(x(i) + h, v(i) + v1(i)*h + h*p3/2, v1(i) + p3);
        
        v(i+1) = v(i) + h * (v1(i) + (p1 + p2 + p3) / 6);
        v1(i+1) = v1(i) + (p1 + 2*p2 + 2*p3 + p4) / 6;
    end

    % Step 4: Combine u and v using Linear Shooting formula to satisfy y(b) = beta
    y = u + ((beta - u(n+1)) / v(n+1)) * v;

    % Step 5: Calculate Exact Solution (ey)
    ey = (1/6)*x.^3.*exp(x) - (5/3)*x.*exp(x) + 2*exp(x) - x - 2;

    % Step 6: Plot Numerical vs Exact Solution
    plot(x, y, '-b', 'LineWidth', 1.5);   % Blue solid line for numerical result
    hold on;                              % Retain current plot
    stem(x, ey, '*k', 'MarkerSize', 6);   % Black discrete stems for exact result
    
    legend('Numerical Result (Linear Shooting)', 'Exact Result', 'Location', 'southwest');
    xlabel('x axis');
    ylabel('y axis');
    title('Solution of Linear BVP using Direct Shooting Method');
    grid on;
    hold off;

    % Step 7: Display results in a formatted table
    fprintf('      x          Approximate        Exact           Error\n');
    fprintf('-----------------------------------------------------------------\n');
    for i = 1:n+1
        fprintf('%11.5f    %11.5f    %11.5f    %11.5f\n', x(i), y(i), ey(i), abs(ey(i) - y(i)));
    end
end

% Sub-function 1: Non-homogeneous equation u'' = 2u' - u + x*e^x - x
function z = f(x, u, u1)
    z = 2*u1 - u + x*exp(x) - x;
end

% Sub-function 2: Homogeneous equation v'' = 2v' - v
function z1 = g(x, v, v1)
    z1 = 2*v1 - v;
end