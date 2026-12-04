function wave_equation_14
clc; clf; clear all; 

% Step 1: Initialize parameters and grid sizes
a = 0;                  % Left spatial boundary (x = 0)
b = 1;                  % Right spatial boundary (x = 1)
c = 1;                  % Wave speed constant (c^2 = 1)
C1 = 0;                 % Left boundary condition: u(0, t) = 0
C2 = 0;                 % Right boundary condition: u(1, t) = 0
m = 10;                 % Number of time steps
n = 7;                  % Number of spatial grid points
tf = 0.04;              % Final time (t = 0.04)

h = (b - a) / (n - 1);  % Spatial step size (delta x)
k = (tf - 0) / (m - 1); % Time step size (delta t)

r = (c * k) / h;        % Courant number (Stability: r <= 1)

s1 = 1 - r^2;           % Coefficient for first time step
s2 = 2 - 2*r^2;         % Coefficient for subsequent time steps

% Step 2: Pre-allocate matrix and set Boundary & Initial Conditions
 u = zeros(n, m);
for j = 1:m
    u(1, j) = C1;       % Boundary at x = a
    u(n, j) = C2;       % Boundary at x = b
end

for i = 2:n-1
    u(i, 1) = f(a + (i-1)*h); % Initial displacement u(x, 0)

    % Calculate second time level using initial velocity g(x) = du/dt(x,0)
   
    u(i, 2) = s1*f(a + (i-1)*h) + k*g(a + (i-1)*h) + (r^2)/2 * (f(a + (i-2)*h) + f(a + i*h));
end

%---The above almost similar to Previous Types----

% Step 3: Finite Difference time-stepping loop for Wave Equation
for j = 3:m
    for i = 2:n-1
       u(i, j) = s2*u(i, j-1) -u(i, j-2) + (r^2)*(u(i+1, j-1) +u(i-1, j-1));
    end
end

disp('Numerical Result Matrix:');
disp(num2str(u', '%10.5f'));

% Step 4: Figure 1 - 3D Surface Plot
figure(1);
surfc(u'); colorbar; grid on;
xlabel('x-axis'); ylabel('t-axis'); zlabel('u(x,t)');
title('3D Wave Propagation');

% Step 5: Figure 2 - 2D Comparison at final time t = 0.04
figure(2);
x = linspace(a, b, n);
sum_err = 0.0;
for i = 1:n
    v1(i) =u(i, m);                            % Numerical solution
    v2(i) = cos(tf * pi) * sin(x(i) * pi);      % Exact solution
    sum_err = sum_err + (v1(i) - v2(i))^2;
end
rmse = sqrt(sum_err / length(v1))               % Root Mean Square Error

plot(x, v1, '-r', 'LineWidth', 1.5); hold on;
stem(x, v2, '--', 'MarkerEdgeColor', [0 .5 .5], 'MarkerFaceColor', 'blue');
grid on; hold off;
xlabel('Position (x)'); ylabel('Displacement U');
title('Wave Distribution: Numerical vs Exact');
legend('Approximate Solution', 'Actual Solution');
end

% Sub-function 1: Initial displacement u(x, 0) = sin(pi*x)
function z = f(x)
    z = sin(pi * x);
end

% Sub-function 2: Initial velocity du/dt(x, 0) = 0
function b = g(x)
    b = 0;
end