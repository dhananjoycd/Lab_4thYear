function crank_nicolson_11
clc; clf; clear all; 

% Step 1: Initialize parameters and grid sizes
a = 0;                  % Left spatial boundary (x = 0)
b = 1;                  % Right spatial boundary (x = 1)
c = 1;                  % Thermal diffusivity constant (c^2 = 1)
C1 = 0;                 % Left boundary condition: u(0, t) = 0
C2 = 0;                 % Right boundary condition: u(1, t) = 0
m = 7;                  % Number of time steps
n = 8;                  % Number of spatial grid points
tf = 0.04;              % Final time

h = (b - a) / (n - 1);  % Spatial step size (delta x)
k = (tf - 0) / (m - 1); % Time step size (delta t)
r = (c^2 * k) / (h^2);  % Mesh ratio parameter

s1 = 2 + (2 / r);       % Main diagonal coefficient (implicit side)
s2 = (2 / r) - 2;       % Main diagonal coefficient (explicit side)

% Step 2: Pre-allocate solution matrix and apply conditions
u = zeros(n, m);
for j = 1:m
    u(1, j) = C1;       % Boundary condition at x = a
    u(n, j) = C2;       % Boundary condition at x = b
end

for i = 2:n-1
    u(i, 1) = f(a + (i-1)*h); % Initial condition at t = 0
end

%---The above almost similar to 8/9/10----

% Step 3: Construct Tridiagonal Matrix A
A = zeros(n, n);
A(1, 1) = 1;
A(n, n) = 1;
for i = 2:n-1
    A(i, i-1) = -1; %Upper
    A(i, i)   = s1; %diagonal
    A(i, i+1) = -1; %Lower
end

% Step 4: Solve linear system A * u(:,j) = F(:,j-1) at each time step
F = zeros(n, m-1);
for j = 2:m
    F(1, j-1) = C1;
    F(n, j-1) = C2;
    for i = 2:n-1
        F(i, j-1) = u(i-1, j-1) + s2*u(i, j-1) + u(i+1, j-1);
    end
    u(:, j) = A \ F(:, j-1); % Gaussian elimination to find next time step
end

disp('Numerical Result Matrix:');
disp(num2str(u', '%10.5f'));

% Step 5: Figure 1 - 3D Surface Plot
figure(1);
surfc(u'); colorbar; grid on;
xlabel('x-axis'); ylabel('t-axis'); zlabel('u(x,t)');
title('3D Heat Distribution (Crank-Nicolson)');

% Step 6: Figure 2 - 2D Comparison across all time levels
figure(2);
x = linspace(a, b, n);
h1 = plot(x, u, '-r'); hold on; grid on;
for j = 1:m
    h2 = plot(x, g(x, (j-1)*k), '*y'); % Plot exact solution points
end
legend([h1(1), h2], {'Numerical Solution', 'Exact Solution'});
xlabel('x-axis'); ylabel('u(x,t)');
title('Heat Distribution: Numerical vs Exact');
hold off;
end

% Sub-function 1: Initial Condition u(x, 0) = sin(pi*x)
function z = f(x)
    z = sin(x * pi);
end

% Sub-function 2: Exact Solution u(x, t) = exp(-pi^2 * t) * sin(pi*x)
function z = g(x, t)
    z = exp(-pi^2 * t) * sin(pi * x);
end