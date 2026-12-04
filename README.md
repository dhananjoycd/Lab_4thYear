## Matlab Problems solve, accroding to "A" section by Dhananjoy Chandra Das.

Here is the pdf of index file: [INDEX.pdf](INDEX.pdf)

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
