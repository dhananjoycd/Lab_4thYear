function laplace_17
clc;  clf; clear all;

% Step 1: Define grid size and spatial domain [a,b] x [c,d]
m = 10; n = 10;         % Grid points along x-axis and y-axis
a = 1; b = 2;           % x-domain: 1 < x < 2
c = 0; d = 1;           % y-domain: 0 < y < 1

u = zeros(m,n);        % Pre-allocate potential matrix
x = linspace(a, b, m);  % x-coordinates
y = linspace(c, d, n);  % y-coordinates

% Step 2: Apply Boundary Conditions on all 4 edges
for i = 1:m
    u(i, 1) = 2 * log(x(i));            % Bottom edge: u(x, 0)
    u(i, n) = log(x(i)^2 + 1);          % Top edge: u(x, 1)
end

for j = 2:n
    u(1, j) = log(y(j)^2 + 1);          % Left edge: u(1, y)
    u(m, j) = log(y(j)^2 + 4);          % Right edge: u(2, y)
end

% Step 3: Gauss-Seidel / Jacobi Iterative Method to solve Laplace Equation
tol = 0.0001;           % Convergence tolerance
for k = 1:1000
    temp1 = u;          % Store previous iteration values
    for i = 2:m-1
        for j = 2:n-1
            % 5-point finite difference average formula
            u(i, j) = (u(i+1, j) + u(i-1, j) + u(i, j+1) + u(i, j-1)) / 4;
        end
    end
    % Check if maximum difference between iterations is less than tolerance
    if max(max(abs(u - temp1))) < tol
        fprintf('Converged in %d iterations.\n', k);
        disp('Numerical Solution Matrix u'':');
        disp(num2str(u', '%10.5f'));
        break;
    end
end

% Step 4: Figure 1 - 3D Surface Plot
figure(1);
surfc(x, y, u'); colorbar; grid on;
xlabel('x-axis'); ylabel('y-axis'); zlabel('u(x,y)');
title('3D Solution of Laplace Equation');

% Step 5: Figure 2 - 2D Comparison with Exact Solution
z = zeros(m,n);
for i = 1:m
    for j = 1:n
        z(i, j) = f(x(i), y(j));        % Compute exact values
    end
end
figure(2);
h1 = plot(x, z, '*y'); hold on;
h2 = plot(x, u, '-r'); grid on;
legend([h1(1), h2(1)], {'Exact Solution', 'Numerical Solution'});
xlabel('X-axis'); ylabel('u(x,y)');
title('Laplace Equation: Numerical vs Exact');
hold off;
end

% Sub-function: Exact Solution u(x, y) = ln(x^2 + y^2)
function z = f(x, y)
    z = log(x^2 + y^2);
end