function Shooting_nonlinear_bvp_direct_method
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize boundary interval, step size, tolerance, and conditions
    a = 1;                      % Left boundary point (x = 1)
    b = 2;                      % Right boundary point (x = 2)
    h = 0.1;                    % Step size
    tol = 0.00001;              % Error tolerance for convergence
    n = (b - a) / h;            % Total number of steps
    x = linspace(a, b, n + 1);  % Generate equally spaced grid points from a to b
    alpha = 0;                  % Left boundary condition: y(1) = 0
    beta = log(2);              % Right boundary condition: y(2) = ln(2)
    m = 1000;                   % Maximum number of iterations allowed
    tk = (beta - alpha) / (b - a); % Initial guess for unknown slope y'(1)
    k = 1;                      % Iteration counter

    % Step 2: Newton's Shooting Method iteration loop
    while k <= m
        % Initial conditions for main nonlinear IVP (u) and sensitivity IVP (v)
        u(1) = alpha;           % u(1) = y(1) = 0
        u1(1) = tk;             % u'(1) = tk (current slope guess)
        v(1) = 0;               % v(1) = du/dtk at x=1 is 0
        v1(1) = 1;              % v'(1) = du'/dtk at x=1 is 1

        % Step 3: Solve both IVPs simultaneously using Direct 4th-Order RK4
        for i = 1:n
            % RK4 slopes for nonlinear equation (u)
            k1 = h * f(x(i), u(i), u1(i));
            k2 = h * f(x(i) + h/2, u(i) + u1(i)*h/2 + h*k1/8, u1(i) + k1/2);
            k3 = h * f(x(i) + h/2, u(i) + u1(i)*h/2 + h*k1/8, u1(i) + k2/2);
            k4 = h * f(x(i) + h, u(i) + u1(i)*h + h*k3/2, u1(i) + k3);
            
            u(i+1) = u(i) + h * (u1(i) + (k1 + k2 + k3) / 6);
            u1(i+1) = u1(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;

            % RK4 slopes for variational/sensitivity equation (v)
            p1 = h * g(x(i), v(i), v1(i), u(i), u1(i));
            p2 = h * g(x(i) + h/2, v(i) + v1(i)*h/2 + h*p1/8, v1(i) + p1/2, u(i), u1(i));
            p3 = h * g(x(i) + h/2, v(i) + v1(i)*h/2 + h*p1/8, v1(i) + p2/2, u(i), u1(i));
            p4 = h * g(x(i) + h, v(i) + v1(i)*h + h*p3/2, v1(i) + p3, u(i), u1(i));
            
            v(i+1) = v(i) + h * (v1(i) + (p1 + p2 + p3) / 6);
            v1(i+1) = v1(i) + (p1 + 2*p2 + 2*p3 + p4) / 6;
        end

        % Step 4: Check if right boundary condition y(2) = beta is satisfied within tolerance
        if (abs(u(n+1) - beta) < tol)
            % Calculate Exact Solution
            ey = log(x);

            % Plot Numerical vs Exact Solution
            plot(x, u, '-b', 'LineWidth', 1.5);   % Blue solid line for numerical result
            hold on;
            stem(x, ey, 'or', 'MarkerSize', 6);   % Red circle stems for exact result
            
            legend('Numerical Result (Nonlinear Shooting)', 'Exact Result', 'Location', 'northwest');
            xlabel('x-axis');
            ylabel('y-axis');
            title('Nonlinear BVP Solution using Shooting Method & Direct RK4');
            grid on;
            hold off;

            % Print formatted comparison table
            fprintf('      x          Approximate        Exact           Error\n');
            fprintf('-----------------------------------------------------------------\n');
            for i = 1:n+1
                fprintf('%11.5f    %11.5f    %11.5f    %11.5f\n', x(i), u(i), ey(i), abs(ey(i) - u(i)));
            end
            fprintf('\nNumber of iterations = %d\n', k);
            break; % Exit the while loop since solution converged
        else
            % Step 5: Update slope guess tk using Newton's Method
            tk = tk - (u(n+1) - beta) / v(n+1);
            k = k + 1;
        end
    end
end

% Sub-function 1: Nonlinear ODE y'' = -(y')^2 - y + ln(x)
function z1 = f(x, u, u1)
    z1 = -(u1)^2 - u + log(x);
end

% Sub-function 2: Partial derivative / Variational equation v'' = -v - 2*u'*v'
function z2 = g(x, v, v1, u, u1)
    z2 = -v - 2*u1*v1;
end