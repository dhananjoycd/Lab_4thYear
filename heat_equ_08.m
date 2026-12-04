function heat_equ_08
clc; clf; clear all; 

% Step 1: Initialize parameters and grid sizes
a = 0;                  % Left spatial boundary (x = 0)
b = 1;                  % Right spatial boundary (x = 1)
c = 1;                  % Thermal diffusivity constant (c^2 = 1)
C1 = 0;                 % Left boundary condition: u(0, t) = 0
C2 = 0;                 % Right boundary condition: u(1, t) = 0
m = 12;                 % Number of time steps
n = 10;                 % Number of spatial grid points
tf = 0.04;              % Final time (t = 0.04)

h = (b - a) / (n - 1);  % Spatial step size (delta x)
k = (tf - 0) / (m - 1); % Time step size (delta t)
r = (c^2 * k) / (h^2)  % Mesh ratio (Stability condition: 0 < r <= 0.5)

% Step 2: Pre-allocate solution matrix and apply conditions
u = zeros(n, m);        % Matrix to store temperature values
for j = 1:m
    u(1, j) = C1;       % Apply left boundary condition
    u(n, j) = C2;       % Apply right boundary condition
end

for i = 2:n-1
    u(i, 1) = f(a + (i-1)*h); % Apply initial condition at t = 0
end

% Step 3: Explicit Finite Difference time-stepping loop
for j = 2:m
    for i = 2:n-1
        u(i, j) = r*u(i-1, j-1) + (1 - 2*r)*u(i, j-1) + r*u(i+1, j-1);
    end
end

% Display numerical output table
disp('Numerical Result Matrix (Rows = Time, Columns = Space):');
disp(num2str(u', '%10.5f'));

% Step 4: Figure 1 - 3D Surface Plot
figure(1);
surfc(u');              % 3D surface plot with contour
colorbar; grid on;
xlabel('x-axis'); ylabel('t-axis'); zlabel('u(x,t)');
title('3D Heat Distribution (Explicit Method)');

% Step 5: Figure 2 - 2D Comparison at final time t = tf
x = linspace(a, b, n);  % Spatial grid vector
figure(2);
sum_err = 0.0;
for i = 1:n
    v1(i) = u(i, m);                            % Numerical solution at t = tf
    v2(i) = exp(-pi^2 * tf) * sin(x(i) * pi);   % Exact solution at t = tf
    sum_err = sum_err + (v1(i) - v2(i))^2;      % Sum of squared errors
end
rmse = sqrt(sum_err / length(v1))             % Root Mean Square Error (RMSE)

plot(x, v1, '-r', 'LineWidth', 1.5); hold on;
stem(x, v2, '--', 'MarkerEdgeColor', [0 .5 .5], 'MarkerFaceColor', 'blue');
grid on; hold off;
title('Heat Equation: Numerical vs Exact Solution');
legend('Approximate Solution', 'Actual Solution');
end

% Sub-function for Initial Condition: u(x, 0) = sin(pi*x)
function z = f(x)
    z = sin(x * pi);
end

% কোনো লাইনের শেষে সেমিকোলন (;) না দিলে, 
% ওই ভেরিয়েবলের মান স্বয়ংক্রিয়ভাবে Command Window-তে প্রিন্ট হয়