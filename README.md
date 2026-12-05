## Matlab Problems solve, accroding to "A" section by Dhananjoy Chandra Das.

Here is the pdf of index file: [INDEX.pdf](INDEX.pdf)

> **Download a print-ready PDF:** [Open the A4 print view](Printable_README.html) · [View the print helper source](build_printable_pdf.py)
>
> This opens a print-ready A4 page with page margins and wrapped, monospaced code. Choose **Save as PDF** in the browser dialog. The code remains selectable in the PDF, although the PDF cannot have a clickable copy button.
## Type 01: Scalar Initial Value Problem (Classical RK4)

### 1. Problem - 01 (Full Question)

Solve the initial-value problem dy/dt = −5y + 5t² + 2t, 0 ≤ t ≤ 1, y(0) = ⅓, using the classical fourth-order Runge–Kutta (RK4) method with step size h = 0.1. Compare the numerical solution with the exact solution y(t) = t² + ⅓e^(−5t).

### 2. Code with Comments

```matlab
function rk4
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
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p1.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_1.png)

## Type 02: Shooting Method

### Problem - 05 (Full Question)

Use the linear shooting Algorithm to approximate the solution to the boundary value problem and compare the result to the actual solution:

$$y'' = 2y' - y + xe^x - x, \quad 0 \le x \le 2, \quad y(0) = 0, \quad y(2) = -4; \quad \text{with } h = 0.1$$

$$\text{actual solution : } y(x) = \frac{1}{6}x^3e^x - \frac{5}{3}xe^x + 2e^x - x - 2$$

### 2. Code with Comments

```matlab
function linear_shooting_5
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
    stem(x, ey, '*r', 'MarkerSize', 6);   % Black discrete stems for exact result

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

```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p5.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_5.png)

### Problem - 06 (Full Question)

Use non-linear shooting method to approximate the solution of $y'' = -(y')^2 - y + \ln(x)$ for $1 \le x \le 2$ with $y(1) = 0$ and $y(2) = \ln 2$.
Use $h = 0.1$, $m = 10$ and compare the result with the actual solution $y = \ln(x)$

### 2. Code with Comments

```matlab
function non_linear_shooting_6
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
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p6.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_6.png)
33

## Type 03: Cubic Spline Interpolation

### Problem - 07 (Full Question)

Find the values of y when x=2, using natural cubic spline interpolation

| x   | 0.0  | 0.6  | 1.5  | 1.7  | 1.9  | 2.1 | 2.3  | 2.6  | 2.8 | 3.0  | 3.6  | 4.7  |
| --- | ---- | ---- | ---- | ---- | ---- | --- | ---- | ---- | --- | ---- | ---- | ---- |
| y   | -0.8 | -.34 | 0.59 | 0.59 | 0.23 | 0.1 | 0.28 | 1.03 | 1.5 | 1.44 | 0.74 | -.82 |

### 2. Code with Comments

```matlab
function cubic_spline_07
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Input given data points (x, y) and target interpolating points (p)
    x = [0.0 0.6 1.5 1.7 1.9 2.1 2.3 2.6 2.8 3.0 3.6 4.7];
    y = [-0.8 -0.34 0.59 0.59 0.23 0.10 0.28 1.03 1.50 1.44 0.74 -0.82];
    p = [1.6 2 2.5 3.5 4.7 0];  % Points where interpolated values are required

    n = length(x) - 1;          % Number of sub-intervals

    % Step 2: Calculate step sizes k(i) = h_i and divided differences m(i)
    for i = 1:n
        k(i) = x(i+1) - x(i);
        m(i) = (y(i+1) - y(i)) / k(i);
    end

    % Step 3: Construct the Tridiagonal Matrix A and Right-Hand Side vector b
    A = zeros(n-1, n-1);        % Pre-allocate matrix A with zeros
    b = zeros(1, n-1);          % Pre-allocate vector b with zeros

    for i = 1:n-1
        A(i,i) = 2 * (k(i) + k(i+1));   % Main diagonal elements
        b(i) = 6 * (m(i+1) - m(i));     % RHS vector elements
    end

    for i = 2:n-1
        A(i-1,i) = k(i);                % Upper diagonal elements
        A(i,i-1) = k(i);                % Lower diagonal elements
    end

    % Step 4: Solve for second derivatives w(i) (Natural Spline: w(1) = w(n+1) = 0)
    z = A \ b';                 % Solve linear system A*z = b'
    w(1) = 0;                   % Natural boundary condition at left end
    for i = 2:n
        w(i) = z(i-1);
    end
    w(n+1) = 0;                 % Natural boundary condition at right end

    % Step 5: Plot given data points and the piecewise Cubic Spline curves
    plot(x, y, 'ok', 'MarkerFaceColor', 'k', 'MarkerSize', 6); % Given data points
    hold on;

    for i = 1:n
        sx = x(i):0.01:x(i+1);  % Fine grid within i-th sub-interval
        F = (w(i+1)/(6*k(i)))*(sx - x(i)).^3 - (w(i)/(6*k(i)))*(sx - x(i+1)).^3 ...
            + (y(i+1)/k(i) - w(i+1)*k(i)/6)*(sx - x(i)) ...
            - (y(i)/k(i) - w(i)*k(i)/6)*(sx - x(i+1));
        h_curve = plot(sx, F, '-b', 'LineWidth', 1.5); % Plot i-th cubic polynomial
    end

    % Step 6: Evaluate and plot interpolated values at points p(j)
    sp = zeros(1, length(p));
    for j = 1:length(p)
        for i = 1:n
            if (p(j) >= x(i) && p(j) < x(i+1))
                sp(j) = (w(i+1)/(6*k(i)))*(p(j) - x(i))^3 - (w(i)/(6*k(i)))*(p(j) - x(i+1))^3 ...
                        + (y(i+1)/k(i) - w(i+1)*k(i)/6)*(p(j) - x(i)) ...
                        - (y(i)/k(i) - w(i)*k(i)/6)*(p(j) - x(i+1));
                h_interp = stem(p(j), sp(j), '*r', 'MarkerSize', 8);
            elseif (p(j) == x(n+1))
                sp(j) = y(n+1);
                h_interp = stem(p(j), sp(j), '*r', 'MarkerSize', 8);
            end
        end
    end

    legend([plot(x, y, 'oy', 'MarkerFaceColor', 'y'), h_curve, h_interp], ...
           {'Given Data Points', 'Cubic Spline Curve', 'Interpolated Points'}, 'Location', 'northwest');
    xlabel('x');
    ylabel('S(x)');
    title('Natural Cubic Spline Interpolation');
    grid on;
    hold off;

    % Step 7: Display interpolated results in a formatted table
    fprintf('   Interpolating Points (p)       Interpolated Values S(p)\n');
    fprintf('------------------------------------------------------------\n');
    for i = 1:length(p)
        fprintf('        %11.8f                  %11.8f\n', p(i), sp(i));
    end

end
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p7.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_7.png)

## Type 04: One Dimentional Heat Equations

### Problem - 08 (Full Question)

Approximate the solution of one dimensional heat equation $\frac{\partial u}{\partial t} = \frac{\partial^2 u}{\partial x^2}$ , $0 < x < 1, t > 0$ which subject to the initial condition $u(x,0) = \sin(\pi x)$, $0 < x < 1$ and the boundary conditions $u(0,t) = u(1,t) = 0, t \ge 0$ and compare result at $t = 0.04$ to the actual solution $u(x,t) = e^{-t\pi^2} \sin(\pi x)$

### 2. Code with Comments

```matlab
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
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p8.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_8a.png)

![MATLAB Graphical output](/figures/Figure_8b.png)

### Problem - 09 (Full Question)

Approximate the solution of one dimensional heat equation $\frac{\partial u}{\partial t} = \frac{\partial^2 u}{\partial x^2}$ , $0 < x < \pi, t > 0$ which subject to the initial condition $u(x,0) = \sin(x)$, $0 \le x \le \pi$ and the boundary conditions $u(0,t) = u(\pi,t) = 0, t > 0$ and compare result at $t = 0.5$ to the actual solution $u(x,t) = e^{-t} \sin(x)$

### 2. Code with Comments

```matlab
function heat_equ_09
clc; clf; clear all;

% Step 1: Initialize parameters and grid sizes
a = 0;                  % Left spatial boundary (x = 0)
b = pi;                 % Right spatial boundary (x = pi)
c = 1;                  % Thermal diffusivity constant (c^2 = 1)
C1 = 0;                 % Left boundary condition: u(0, t) = 0
C2 = 0;                 % Right boundary condition: u(pi, t) = 0
m = 12;                 % Number of time steps
n = 10;                 % Number of spatial grid points
tf = 0.5;               % Final time (t = 0.5)

h = (b - a) / (n - 1);  % Spatial step size (delta x)
k = (tf - 0) / (m - 1); % Time step size (delta t)
r = (c^2 * k) / (h^2)   % Mesh ratio (Stability condition: 0 < r <= 0.5)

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
    v2(i) = exp(-tf) * sin(x(i));               % Exact solution at t = tf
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
    z = sin(x);
end

% কোনো লাইনের শেষে সেমিকোলন (;) না দিলে,
% ওই ভেরিয়েবলের মান স্বয়ংক্রিয়ভাবে Command Window-তে প্রিন্ট হয়
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p9.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_9a.png)

![MATLAB Graphical output](/figures/Figure_9b.png)

### Problem - 10 (Full Question)

Approximate the solution of one dimensional heat equation $\frac{\partial u}{\partial t} = \frac{1}{\pi^2}\frac{\partial^2 u}{\partial x^2}$ , $0 < x < 1, t > 0$ which subject to the initial condition $u(x,0) = \cos\pi\left(x - \frac{1}{2}\right)$, $0 \le x \le 1$ and compare result at $t = 0.4$ to the actual solution $u(x,t) = e^{-t}\cos\pi\left(x - \frac{1}{2}\right)$

Changes for Question 10:

- Set $c = \frac{1}{\pi}$ and $t_f = 0.4$.
- Inside the loop, set `v2(i)` $= e^{-t_f} \cos\left(\pi(x_i - 0.5)\right)$.
- In the sub-function below, set $z = \cos\left(\pi(x - 0.5)\right)$.

### 2. Replace this Matlab code in Probelm-08 or Probelm-09

```matlab
c = 1/pi;
tf = 0.4;

% Inside the loop:
v2(i) = exp(-tf) * cos(pi * (x(i) - 0.5));

% Inside the sub-function:
z = cos(pi * (x - 0.5));
```

## Type 05: Crank-Nicolson Heat Equations

### Problem - 11/13 (Full Question)

Use Crank-Nicolson method to approximate the solution of the heat equation $\frac{\partial u}{\partial t} = \frac{\partial^2 u}{\partial x^2}$, $0 < x < 1 \quad 0 < t$, $u(0,t) = u(1,t) = 0$, $u(x,0) = \sin(\pi x)$ and compare result to the actual solution $u(x,t) = e^{-t\pi^2} \sin(\pi x)$

### 2. Code with Comments

```matlab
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
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p11.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_11a.png)
![MATLAB Graphical output](/figures/Figure_11b.png)

### Problem - 12 (Full Question)

Use Crank-Nicolson method to approximate the solution of the heat equation $\frac{\partial u}{\partial t} = \frac{\partial^2 u}{\partial x^2}$, $0 < x < \pi$, $0 < t$, $u(0,t) = u(\pi,t) = 0$, $u(x,0) = \sin(x)$ and compare result to the actual solution $u(x,t) = e^{-t} \sin(x)$

Changes for Question 12:

- Set $b = \pi$ and $t_f = 0.4$.
- In the first sub-function, set $z = \sin(x)$.
- In the second sub-function, set $z = e^{-t} \sin(x)$.

### 2. Replace this Matlab code in Probelm-08 or Probelm-09

```matlab
b = pi;
tf = 0.4;

% In the first sub-function:
z = sin(x);

% In the second sub-function:
z = exp(-t) * sin(x);
```

### Special Alert!

If $0 < x < \mathbf{1}$ $\rightarrow$ $t_f = 0.04$ (smaller limit, so one extra zero after the decimal point). </br>
If $0 < x < \boldsymbol{\pi}$ $\rightarrow$ $t_f = 0.4$ (larger limit $\pi$, so directly $0.4$).

## Type 06: Wave Equations

### Problem - 14 (Full Question)

Approximate one dimensional wave equation $\frac{\partial^2 u}{\partial t^2} = \frac{\partial^2 u}{\partial x^2}$, $0 < x < 1, t > 0$ which subject to the initial condition $u(x,0) = \sin(\pi x)$ and $\frac{\partial u(x,0)}{\partial t} = 0$ for all $0 \le x \le 1$ and the boundary conditions $u(0,t) = u(1,t) = 0, t > 0$ and compare the result at $t = 0.04$ to the actual solution $u(x,t) = \cos(\pi t)\sin(\pi x)$

### 2. Code with Comments

```matlab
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
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p14.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_14a.png)
![MATLAB Graphical output](/figures/Figure_14b.png)

### Problem - 15 (Full Question)

Approximate one dimensional wave equation $\frac{\partial^2 u}{\partial t^2} = \frac{\partial^2 u}{\partial x^2}$ , $0 < x < \pi, t > 0$ which subject to the initial condition $u(x,0) = \sin(x)$ and $\frac{\partial u(x,0)}{\partial t} = 0$ for all $0 \le x \le 1$ and the boundary conditions $u(0,t) = u(1,t) = 0, t > 0$ and compare the result at $t = 0.04$ to the actual solution $u(x,t) = \cos(t)\sin(x)$

**Changes for Question 15:**

- Set $b = \pi$.
- Inside the loop, set `v2(i)` $= \cos(t_f) \sin(x_i)$.
- In the first sub-function, set $z = \sin(x)$.

```matlab
% Changes for Question 15:
b = pi;

% Inside the loop:
v2(i) = cos(tf) * sin(x(i));

% In the first sub-function:
z = sin(x);
```

### Problem - 16 (Full Question)

Approximate one dimensional wave equation $\frac{\partial^2 u}{\partial t^2} = \frac{\partial^2 u}{\partial x^2}$ , $0 < x < 1, t > 0$ which subject to the initial condition $u(x,0) = \sin^3(\pi x)$ and $\frac{\partial u(x,0)}{\partial t} = 0$ for all $0 \le x \le 1$ and the boundary conditions $u(0,t) = u(1,t) = 0, t > 0$ and compare the result at $t = 0.04$ to the actual solution: $u(x,t) = \frac{3}{4} \sin(\pi x) \cos(\pi t) - \frac{1}{4} \sin 3\pi x \cos 3\pi t$

**Changes for Question 16:**

- Set $n = 9$.
- Inside the loop, set `v2(i)` $= \left(\frac{3}{4}\sin(\pi x_i)\cos(\pi t_f)\right) - \left(\frac{1}{4}\sin(3\pi x_i)\cos(3\pi t_f)\right)$.
- In the first sub-function, set $z = \sin^3(\pi x)$.

```matlab
% Changes for Question 16:
n = 9;

% Inside the loop:
v2(i) = ((3/4)*sin(pi*x(i))*cos(pi*tf)) - ((1/4)*sin(3*pi*x(i))*cos(3*pi*tf));

% In the first sub-function:
z = (sin(pi * x))^3;
```

## Type 07: Laplace Equations

### Problem - 17 (Full Question)

Approximate the solution of the laplace equation $\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} = 0$, $0 < y < 1$, $1 < x < 2$; subject to the condition $u(x,0) = 2\ln x$ and $u(x,1) = \ln(x^2+1)$, $1 \le x \le 2$ and $u(1,y) = \ln(y^2+1)$, $u(2,y) = \ln(y^2+4)$, $0 \le y \le 1$. Using the finite difference algorithm. Compare the result to the actual solution $u(x,y) = \ln(x^2+y^2)$

### 2. Code with Comments

```matlab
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
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p17.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_17a.png)
![MATLAB Graphical output](/figures/Figure_17b.png)

### Problem - 18 (Full Question)

Approximate the solution of the laplace equation $\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} = 0$, $0 < y < 1$, $0 < x < 1$ subject to the condition $u(x,0) = 0$ and $u(x,1) = x$, $0 \le x \le 1$ and $u(0,y) = 0$, $u(1,y) = y$, $0 \le y \le 1$. Using the finite difference algorithm. Compare the result to the actual solution $u(x,y) = xy$.

**Changes for Question 18:**

- Set $a = 0$ and $b = 1$.
- In the boundary condition loop, set `u(i, 1) = 0`, `u(i, n) = x(i)`, `u(1, j) = 0`, and `u(m, j) = y(j)`.
- In the sub-function below, set $z = x \cdot y$.

```matlab
% Changes for Question 18:
a = 0; b = 1;

% In the boundary condition loop:
u(i, 1) = 0;
u(i, n) = x(i);
u(1, j) = 0;
u(m, j) = y(j);

% In the sub-function below:
z = x * y;
```

### Problem - 19 (Full Question)

Approximate the solution of the laplace equation $\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} = 0$, $0 < y < 1$, $0 < x < 1$ subject to the condition $u(x,0) = 10$ and $u(x,1) = 0$, $0 \le x \le 1$ and $u(0,y) = 0 = u(1,y)$, $0 \le y \le 1$. Using the finite difference algorithm.

**Changes for Question 19:**

- Set $a = 0$ and $b = 1$.
- In the boundary conditions, set `u(i, 1) = 10`, `u(i, n) = 0`, `u(1, j) = 0`, and `u(m, j) = 0`.
- Since there is no Exact Solution in this question, remove the exact solution loop from Step 5 and keep only `plot(x, u, '-r')`.

```matlab
% Changes for Question 19:
a = 0; b = 1;

% In the boundary conditions:
u(i, 1) = 10;
u(i, n) = 0;
u(1, j) = 0;
u(m, j) = 0;

% In Step 5 (remove the exact solution loop and keep only):

% Step 5: Figure 2 - 2D Numerical Solution Plot
figure(2);
h2 = plot(x, u, '-r'); grid on;
legend(h2(1), {'Numerical Solution'});
xlabel('X-axis'); ylabel('u(x,y)');
title('Laplace Equation: Numerical Solution');
```

## Type 08: Finite Difference Method

### Problem - 20 (Full Question)

Use the finite difference method with $h = 0.1$ to approximate the solution to the boundary value problem $\frac{d^2y}{dx^2} = 2\frac{dy}{dx} - y(x) + xe^x - x$ ; $0 \le x \le 2$, $y(0) = 0$, $y(2) = -4$. Compare the result with the actual solution:
$y(x) = \frac{1}{6}x^3 e^x - \frac{5}{3}x e^x + 2e^x - x - 2$

### 2. Code with Comments

```matlab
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
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p20.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_20.png)

## Type 09: Galerkin Method

### Problem - 21 (Full Question)

Use the galerkin method to approximate the solution of the initial value problem $\frac{d^2y}{dx^2} + y + 2x(1-x) = 0$, $0 < x < 1$ subject to the conditions, $y(0) = 0$, $y(1) = \frac{1}{2}$ and the exact solution is,
$y(x) = 4\cos x - 2x + 2x^2 - \frac{8\cos 1 - 9}{2\sin 1}\sin x - 4$

### 2. Code with Comments

```matlab
function galerkin_auto_solver_21
    clc;     clf;   clear all;

    syms x y Dy D2y                 % Symbolic variables (y = y, Dy = y', D2y = y'')

    % ১. মূল সমীকরণটি বাম পাশে এনে (= 0 আকারে) লেখো:
    ODE_Residual = D2y + y + 2*x*(1 - x);

    % ২. সীমানা (Domain) এবং বাউন্ডারি কন্ডিশন (Boundary Conditions):
    a = 0;                          % বাম সীমানা (x = 0)
    b = 1;                          % ডান সীমানা (x = 1)
    alpha = 0;                      % y(a) = 0
    beta  = 1/2;                    % y(b) = 1/2

    % ৩. প্রশ্নে দেওয়া Exact Solution (তুলনা করার জন্য):
    y_exact_expr = 4*cos(x) - 2*x + 2*x^2 - ((8*cos(1) - 9)/(2*sin(1)))*sin(x) - 4;

    % ৪. বেসিস ফাংশনের সংখ্যা (Number of basis functions):
    n = 6;

    % Step 1: Automatically construct boundary-satisfying function phi_0(x)
    phi0 = alpha + ((beta - alpha) / (b - a)) * (x - a);

    % Step 2: Automatically generate basis functions phi_j(x) = (x - a)^j * (b - x)
    c = sym('c', [1, n]);           % Unknown symbolic coefficients [c1, c2, ..., cn]
    phi = sym(zeros(1, n));
    y_trial = phi0;                 % Trial solution starts with phi_0(x)

    for j = 1:n
        phi(j) = ((x - a)^j) * (b - x);
        y_trial = y_trial + c(j) * phi(j);
    end

    % Step 3: Compute derivatives of y_trial and substitute into ODE_Residual
    dy_trial  = diff(y_trial, x);
    d2y_trial = diff(y_trial, x, 2);
    R = subs(ODE_Residual, [D2y, Dy, y], [d2y_trial, dy_trial, y_trial]);

    % Step 4: Apply Galerkin condition: int_a^b R(x) * phi_i(x) dx = 0
    eqns = sym(zeros(n, 1));
    for i = 1:n
        eqns(i) = int(R * phi(i), x, a, b) == 0;
    end

    % Step 5: Convert symbolic equations into Matrix form (A * C = B) and solve
    [A_sym, B_sym] = equationsToMatrix(eqns, c);
    A = double(A_sym);              % Numeric stiffness matrix A
    B = double(B_sym);              % Numeric load vector B
    C = A \ B;                      % Solve linear system for weights C

    % Step 6: Substitute solved coefficients C into y_trial and evaluate
    y_approx_sym  = subs(y_trial, c, C.');
    y_approx_func = matlabFunction(y_approx_sym, 'Vars', x);
    y_exact_func  = matlabFunction(y_exact_expr, 'Vars', x);

    x_val = linspace(a, b, 20);     % 20 evaluation points in [a, b]
    yG = y_approx_func(x_val);      % Approximate solution values
    yE = y_exact_func(x_val);       % Exact solution values

    % Step 7: Display formatted comparison table matching lab output
    fprintf('     x          approximate      exact        absolute error \n');
    for i = 1:length(x_val)
        fprintf('%11.8f    %11.8f    %11.8f    %11.8f\n', ...
                x_val(i), yG(i), yE(i), abs(yE(i) - yG(i)));
    end

    % Step 8: Plot Exact vs Galerkin Approximate Solution
    plot(x_val, yG, '-r', 'LineWidth', 1.5);
    hold on;       % Galerkin approximation curve
    plot(x_val, yE, '*y', 'MarkerSize', 8.6);         % Exact solution markers

    xlabel('x');
    ylabel('y(x)');
    title('Galerkin Weighted Residual Method');
    legend('Galerkin Approximation', 'Exact Solution', 'Location', 'best');
    grid on;
    hold off;
end
```

### 3. Output Section

#### Numerical Output (Command Window)

![MATLAB Command Window output](/numerical_output/p21.PNG)

#### Graphical Output

![MATLAB Graphical output](/figures/Figure_21.png)

---


---

### Download / print this lab as A4 PDF

[**Open the A4 print view and save as PDF**](Printable_README.html)

The print view is sized for A4 paper, uses consistent page margins, and preserves MATLAB code as monospaced text. Long code lines wrap inside the page; if you need to copy code, use the source files linked in this README or select the text in your PDF viewer. In the browser print window, choose **Save as PDF** to download a PDF copy.
## About the Author

<div align="center">

<img src="https://www.dhananjoy.dev/images/logo.png" alt="Dhananjoy Chandra Das" width="150" style="border-radius:50%;" />

### Dhananjoy Chandra Das

**Mathematics Student · Web Developer · Educator · Research Enthusiast**

B.Sc. (Hons.) student in Mathematics at the **University of Rajshahi**, with interests in numerical computing, mathematical modeling, and problem-solving through code.

[![Web](https://img.shields.io/badge/Portfolio-dhananjoy.dev-111827?style=for-the-badge&logo=vercel&logoColor=white)](https://www.dhananjoy.dev/)
[![LinkedIn](https://img.shields.io/badge/LinkedIn-Connect-0A66C2?style=for-the-badge&logo=linkedin&logoColor=white)](https://www.linkedin.com/in/dhananjoycd)
[![Facebook](https://img.shields.io/badge/Facebook-Follow-0866FF?style=for-the-badge&logo=facebook&logoColor=white)](https://www.facebook.com/official.dhananjoycd)
[![WhatsApp](https://img.shields.io/badge/WhatsApp-Chat-25D366?style=for-the-badge&logo=whatsapp&logoColor=white)](https://wa.me/8801609000223)

</div>
