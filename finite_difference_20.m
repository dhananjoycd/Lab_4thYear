function finite_difference_20
clc; clf;  clear all;

% Step 1: Initialize domain, boundary values, and step size
a = 0; b = 2;                 % Left-->Right boundary (x = 0,x = 2 )
h = 0.1;                      % Step size
n = (b - a) / h;              % Number of subintervals
alpha = 0; beta = -4;         % Boundary condition y(0) = 0 and y(2) = -4

x = linspace(a, b, n+1);      % Spatial grid points

% Step 2: Construct Tridiagonal Matrix A and Right-Hand Side Vector D
A = zeros(n+1, n+1);
D = zeros(n+1, 1);

A(1, 1) = 1;            % First row for y(a) = alpha
A(n+1, n+1) = 1;        % Last row for y(b) = beta
D(1) = alpha;
D(n+1) = beta;

for i = 2:n
    A(i, i-1) = 1 + (h/2) * p(x(i));    % Sub-diagonal coefficient
    A(i, i)   = -h^2 * q(x(i)) - 2;     % Main diagonal coefficient
    A(i, i+1) = 1 - (h/2) * p(x(i));    % Super-diagonal coefficient
    D(i)      = h^2 * r(x(i));          % Right-hand side term
end

% Step 3: Solve linear system A * y = D
y = A \ D;

% Step 4: Compute Exact Solution and Absolute Error
ey = (1/6)*x.^3.*exp(x) - (5/3)*x.*exp(x) + 2*exp(x) - x - 2;
diff = abs(ey' - y);

disp('Finite Difference Method Results:');
fprintf('      x        y       y-exact      diff\n');
disp([x', y, ey', diff]);

% Step 5: Plot Numerical vs Exact Solution
plot(x, y, '-r', 'LineWidth', 1.5); hold on;
plot(x, ey, '*y', 'MarkerSize', 6); grid on;
xlabel('x-axis'); ylabel('y(x)');
legend('Approximate Solution', 'Exact Solution', 'Location', 'best');
title('BVP Solution using Finite Difference Method');
hold off;
end

% Sub-functions for ODE: y'' = p(x)*y' + q(x)*y + r(x)
function z1 = p(x)
    z1 = 2;         %coefficent of y'
end

function z2 = q(x)
    z2 = -1;         %coefficent of y
end
function z3 = r(x)
    z3 = x * exp(x) - x;   % all variable without y terms
end