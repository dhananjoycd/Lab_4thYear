# Numerical Analysis Lab Solutions in MATLAB

This README documents all seven MATLAB programs in this folder. Each problem follows the same order: full question, commented code, output and figure placeholders, and a short exam hint.

Run each function in MATLAB, paste its actual Command Window output, and save your own figure at the path shown.

---

## Problem 1: Second-Order Initial Value Problem (Direct RK4 Method)

### 1. Problem Title (Full Question)

Solve x^2 y″ - 2x y′ + 2y = x^3 ln(x), 1 <= x <= 2, y(1)=1, y′(1)=0, with direct RK4 and h=0.1. Compare with y=(7/4)x+(1/2)x^3 ln(x)-(3/4)x^3.

### 2. Code with Comments

```matlab
function rk_2ndorder_directmethod
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize given parameters and interval
    a = 1;                      % Initial value of x
    b = 2;                      % Final value of x
    alpha1 = 1;                 % Initial condition u(1) = y(1) = 1
    alpha2 = 0;                 % Initial condition u'(1) = y'(1) = 0
    h = 0.1;                    % Step size
    n = (b - a) / h;            % Total number of steps
    x = linspace(a, b, n + 1);  % Generate equally spaced points from a to b
 

    u(1) = alpha1;              % Assign initial value of y(x)
    u1(1) = alpha2;             % Assign initial value of y'(x)

    % Step 2: Direct 4th-Order Runge-Kutta loop for 2nd-Order ODE
    for i = 1:n
        k1 = h * f(x(i), u(i), u1(i));
        k2 = h * f(x(i) + h/2, u(i) + u1(i)*h/2 + h*k1/8, u1(i) + k1/2);
        k3 = h * f(x(i) + h/2, u(i) + u1(i)*h/2 + h*k1/8, u1(i) + k2/2);
        k4 = h * f(x(i) + h, u(i) + u1(i)*h + h*k3/2, u1(i) + k3);
        
        % Update next values of u (y) and u1 (y')
        u(i+1) = u(i) + h * (u1(i) + (k1 + k2 + k3) / 6);
        u1(i+1) = u1(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;
    end

    % Step 3: Calculate Exact Solution (eu)
    eu = (7/4)*x + (1/2)*(x.^3).*log(x) - (3/4)*(x.^3);

    % Step 4: Plot Approximate vs Exact Solution
    plot(x, u, '-b', 'LineWidth', 1.5);   % Blue solid line for RK4 approximation
    hold on;                              % Retain current plot
    stem(x, eu, '*k', 'MarkerSize', 7);   % Black discrete stems for exact solution
    
    legend('Approximate Solution (Direct RK4)', 'Actual Solution (Exact)', 'Location', 'northeast');
    xlabel('x');
    ylabel('y(x)');
    title('Direct RK4 Solution of 2nd-Order ODE');
    grid on;
    hold off;

    % Step 5: Display results in a formatted table
    fprintf('      x          Approximate        Exact           Error\n');
    fprintf('-----------------------------------------------------------------\n');
    for i = 1:n+1
        fprintf('%11.5f    %11.5f    %11.5f    %11.5f\n', x(i), u(i), eu(i), abs(eu(i) - u(i)));
    end
end

% Sub-function defining y'' = f(x, y, y') where u = y and u1 = y'
function z = f(x, u, u1)
    z = (2/x)*u1 - (2*u)/(x^2) + x*log(x);
end
```

### 3. Output Section

#### Numerical Output (Command Window)

Run `rk_2ndorder_directmethod` in MATLAB and paste its actual output below.

```text
[Paste the actual MATLAB output here]
```

#### Graphical Output

Save your MATLAB figure as `figures/rk_2ndorder_directmethod.png` and add it here.

![Problem 1: Second-Order Initial Value Problem (Direct RK4 Method)](figures/rk_2ndorder_directmethod.png)

### 4. Hints

→ Rewrite as y″=f(x,y,y′) -> calculate RK4 stages -> update y and y′ -> compare with exact solution and error.

---

## Problem 2: Linear Boundary Value Problem (Linear Shooting with Direct RK4)

### 1. Problem Title (Full Question)

Solve y″=2y′-y+xe^x-x, 0<=x<=2, y(0)=0, y(2)=-4, using linear shooting and direct RK4 with h=0.1. Compare with y=(1/6)x^3e^x-(5/3)xe^x+2e^x-x-2.

### 2. Code with Comments

```matlab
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
```

### 3. Output Section

#### Numerical Output (Command Window)

Run `linear_bvp_direct_method` in MATLAB and paste its actual output below.

```text
[Paste the actual MATLAB output here]
```

#### Graphical Output

Save your MATLAB figure as `figures/linear_bvp_direct_method.png` and add it here.

![Problem 2: Linear Boundary Value Problem (Linear Shooting with Direct RK4)](figures/linear_bvp_direct_method.png)

### 4. Hints

→ Solve nonhomogeneous u and homogeneous v IVPs with RK4 -> combine y=u+((beta-u(b))/v(b))v -> satisfy the right boundary.

---

## Problem 3: Nonlinear Boundary Value Problem (Newton Shooting with Direct RK4)

### 1. Problem Title (Full Question)

Solve y″=-(y′)^2-y+ln(x), 1<=x<=2, y(1)=0, y(2)=ln(2), with Newton shooting and direct RK4, h=0.1, tolerance 10^-5. Compare with y=ln(x).

### 2. Code with Comments

```matlab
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
```

### 3. Output Section

#### Numerical Output (Command Window)

Run `Shooting_nonlinear_bvp_direct_method` in MATLAB and paste its actual output below.

```text
[Paste the actual MATLAB output here]
```

#### Graphical Output

Save your MATLAB figure as `figures/Shooting_nonlinear_bvp_direct_method.png` and add it here.

![Problem 3: Nonlinear Boundary Value Problem (Newton Shooting with Direct RK4)](figures/Shooting_nonlinear_bvp_direct_method.png)

### 4. Hints

→ Guess initial slope -> integrate u and sensitivity v with RK4 -> Newton update the slope -> stop when boundary residual is within tolerance.

---

## Problem 4: Natural Cubic Spline Interpolation

### 1. Problem Title (Full Question)

Construct a natural cubic spline with S″(x0)=S″(xn)=0 through x=[0.0,0.6,1.5,1.7,1.9,2.1,2.3,2.6,2.8,3.0,3.6,4.7], y=[-0.8,-0.34,0.59,0.59,0.23,0.10,0.28,1.03,1.50,1.44,0.74,-0.82]. Evaluate at p=[1.6,2.0,2.5,3.5,4.7,0.0].

### 2. Code with Comments

```matlab
function cubic_spline_any
    clc;        % Clear the command window
    clear all;  % Remove all variables from the workspace
    clf;        % Clear the current figure window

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
        h_curve = plot(sx, F, '-r', 'LineWidth', 1.5); % Plot i-th cubic polynomial
    end

    % Step 6: Evaluate and plot interpolated values at points p(j)
    sp = zeros(1, length(p));
    for j = 1:length(p)
        for i = 1:n
            if (p(j) >= x(i) && p(j) < x(i+1))
                sp(j) = (w(i+1)/(6*k(i)))*(p(j) - x(i))^3 - (w(i)/(6*k(i)))*(p(j) - x(i+1))^3 ...
                        + (y(i+1)/k(i) - w(i+1)*k(i)/6)*(p(j) - x(i)) ...
                        - (y(i)/k(i) - w(i)*k(i)/6)*(p(j) - x(i+1));
                h_interp = stem(p(j), sp(j), '*b', 'MarkerSize', 8);
            elseif (p(j) == x(n+1))
                sp(j) = y(n+1);
                h_interp = stem(p(j), sp(j), '*b', 'MarkerSize', 8);
            end
        end
    end

    legend([plot(x, y, 'ok', 'MarkerFaceColor', 'k'), h_curve, h_interp], ...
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

Run `cubic_spline_any` in MATLAB and paste its actual output below.

```text
[Paste the actual MATLAB output here]
```

#### Graphical Output

Save your MATLAB figure as `figures/cubic_spline_any.png` and add it here.

![Problem 4: Natural Cubic Spline Interpolation](figures/cubic_spline_any.png)

### 4. Hints

→ Compute interval widths and divided differences -> solve the tridiagonal system for second derivatives -> evaluate each interval cubic at p.

---

## Problem 5: Scalar Initial Value Problem (Classical RK4)

### 1. Problem Title (Full Question)

Solve y′=-5y+5t^2+2t, 0<=t<=1, y(0)=1/3, with classical RK4 and h=0.1. Compare with y=t^2+(1/3)e^(-5t).

### 2. Code with Comments

```matlab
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
```

### 3. Output Section

#### Numerical Output (Command Window)

Run `classical_rk_4_pb_01` in MATLAB and paste its actual output below.

```text
[Paste the actual MATLAB output here]
```

#### Graphical Output

Save your MATLAB figure as `figures/classical_rk_4_pb_01.png` and add it here.

![Problem 5: Scalar Initial Value Problem (Classical RK4)](figures/classical_rk_4_pb_01.png)

### 4. Hints

→ Set interval, step size, and initial value -> compute k1-k4 -> apply weighted average -> compare with exact solution.

---

## Problem 6: System of First-Order ODEs (Classical RK4)

### 1. Problem Title (Full Question)

Solve u1′=3u1+2u2-(2x^2+1)e^(2x), u2′=4u1+u2+(x^2+2x-4)e^(2x), 0<=x<=1, u1(0)=u2(0)=1, using RK4 with h=0.1. Compare with exact solutions in code.

### 2. Code with Comments

```matlab
function rk_system_1storder
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize given parameters and interval
    a = 0;                      % Initial value of x
    b = 1;                      % Final value of x
    alpha1 = 1;                 % Initial condition u1(0) = 1
    alpha2 = 1;                 % Initial condition u2(0) = 1
    h = 0.1;                    % Step size
    n = (b - a) / h;            % Total number of steps
    x = linspace(a, b, n + 1);  % Generate equally spaced points from a to b
    u1(1) = alpha1;             % Assign initial value to u1
    u2(1) = alpha2;             % Assign initial value to u2

    % Step 2: 4th-Order Runge-Kutta (RK4) loop for System of ODEs
    for i = 1:n
        % Calculate 1st slopes (k1 for u1, p1 for u2)
        k1 = h * f1(x(i), u1(i), u2(i));
        p1 = h * f2(x(i), u1(i), u2(i));
        
        % Calculate 2nd slopes (k2 for u1, p2 for u2)
        k2 = h * f1(x(i) + h/2, u1(i) + k1/2, u2(i) + p1/2);
        p2 = h * f2(x(i) + h/2, u1(i) + k1/2, u2(i) + p1/2);
        
        % Calculate 3rd slopes (k3 for u1, p3 for u2)
        k3 = h * f1(x(i) + h/2, u1(i) + k2/2, u2(i) + p2/2);
        p3 = h * f2(x(i) + h/2, u1(i) + k2/2, u2(i) + p2/2);
        
        % Calculate 4th slopes (k4 for u1, p4 for u2)
        k4 = h * f1(x(i) + h, u1(i) + k3, u2(i) + p3);
        p4 = h * f2(x(i) + h, u1(i) + k3, u2(i) + p3);
        
        % Update next values of u1 and u2 using weighted average
        u1(i+1) = u1(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;
        u2(i+1) = u2(i) + (p1 + 2*p2 + 2*p3 + p4) / 6;
    end

    % Step 3: Calculate Exact Solutions (eu1 and eu2)
    eu1 = (1/3)*exp(5*x) - (1/3)*exp(-x) + exp(2*x);
    eu2 = (1/3)*exp(5*x) + (2/3)*exp(-x) + (x.^2).*exp(2*x);

    % Step 4: Plot Approximate vs Exact Solutions for both u1 and u2
    plot(x, u1, '-r', 'LineWidth', 1.5);   % Red solid line for approximate u1
    hold on;
    stem(x, eu1, '*r', 'MarkerSize', 7);   % Red discrete stems for exact u1
    plot(x, u2, '-k', 'LineWidth', 1.5);   % Black solid line for approximate u2
    stem(x, eu2, '*k', 'MarkerSize', 7);   % Black discrete stems for exact u2
    
    legend('Approx u1', 'Exact u1', 'Approx u2', 'Exact u2', 'Location', 'northwest');
    xlabel('x');
    ylabel('u_1(x), u_2(x)');
    title('RK4 Solution of System of 1st-Order ODEs');
    grid on;
    hold off;

    % Step 5: Display results in a formatted table
    fprintf('      x           u1            u2            eu1           eu2\n');
    fprintf('---------------------------------------------------------------------\n');
    for i = 1:n+1
        fprintf('%11.5f   %11.5f   %11.5f   %11.5f   %11.5f\n', x(i), u1(i), u2(i), eu1(i), eu2(i));
    end
end

% Sub-function 1: Defines du1/dx = f1(x, u1, u2)
function z1 = f1(x, u1, u2)
    z1 = 3*u1 + 2*u2 - (2*x^2 + 1)*exp(2*x);
end

% Sub-function 2: Defines du2/dx = f2(x, u1, u2)
function z2 = f2(x, u1, u2)
    z2 = 4*u1 + u2 + (x^2 + 2*x - 4)*exp(2*x);
end
```

### 3. Output Section

#### Numerical Output (Command Window)

Run `rk_system_1storder` in MATLAB and paste its actual output below.

```text
[Paste the actual MATLAB output here]
```

#### Graphical Output

Save your MATLAB figure as `figures/rk_system_1storder.png` and add it here.

![Problem 6: System of First-Order ODEs (Classical RK4)](figures/rk_system_1storder.png)

### 4. Hints

→ Compute both slopes at each RK4 stage -> update u1 and u2 with weighted averages -> compare both with exact solutions.

---

## Problem 7: Second-Order IVP as a First-Order System (RK4)

### 1. Problem Title (Full Question)

Solve x^2y″-2xy′+2y=x^3ln(x), 1<=x<=2, y(1)=1, y′(1)=0, with h=0.1. Set u1=y, u2=y′ and solve u1′=u2, u2′=(2/x)u2-(2/x^2)u1+xln(x). Compare with the exact solution from Problem 1.

### 2. Code with Comments

```matlab
function ode_system
    clc;        % Clear the command window
    clf;        % Clear the current figure window
    clear all;  % Remove all variables from the workspace

    % Step 1: Initialize given parameters and interval
    a = 1;                      % Initial value of t
    b = 2;                      % Final value of t
    alpha1 = 1;                 % Initial condition u1(1) = y(1) = 1
    alpha2 = 0;                 % Initial condition u2(1) = y'(1) = 0
    h = 0.1;                    % Step size
    n = (b - a) / h;            % Total number of steps
    t = linspace(a, b, n + 1);  % Generate equally spaced points from a to b
    u1(1) = alpha1;             % Assign initial value to u1
    u2(1) = alpha2;             % Assign initial value to u2

    % Step 2: 4th-Order Runge-Kutta (RK4) loop for the 2nd-Order ODE system
    for i = 1:n
        % Calculate 1st slopes (k1 for u1, p1 for u2)
        k1 = h * f1(t(i), u1(i), u2(i));
        p1 = h * f2(t(i), u1(i), u2(i));
        
        % Calculate 2nd slopes (k2 for u1, p2 for u2)
        k2 = h * f1(t(i) + h/2, u1(i) + k1/2, u2(i) + p1/2);
        p2 = h * f2(t(i) + h/2, u1(i) + k1/2, u2(i) + p1/2);
        
        % Calculate 3rd slopes (k3 for u1, p3 for u2)
        k3 = h * f1(t(i) + h/2, u1(i) + k2/2, u2(i) + p2/2);
        p3 = h * f2(t(i) + h/2, u1(i) + k2/2, u2(i) + p2/2);
        
        % Calculate 4th slopes (k4 for u1, p4 for u2)
        k4 = h * f1(t(i) + h, u1(i) + k3, u2(i) + p3);
        p4 = h * f2(t(i) + h, u1(i) + k3, u2(i) + p3);
        
        % Update next values of u1 and u2 using weighted average
        u1(i+1) = u1(i) + (k1 + 2*k2 + 2*k3 + k4) / 6;
        u2(i+1) = u2(i) + (p1 + 2*p2 + 2*p3 + p4) / 6;
    end

    % Step 3: Calculate Exact Solution (eu1)
    eu1 = (7/4)*t + (1/2)*(t.^3).*log(t) - (3/4)*(t.^3);

    % Step 4: Plot Approximate vs Exact Solution
    plot(t, u1, '-b', 'LineWidth', 1.5);   % Blue solid line for RK4 approximation
    hold on;
    stem(t, eu1, '*r', 'MarkerSize', 7);   % Red discrete stems for exact solution
    
    legend('Approximate Solution (RK4)', 'Actual Solution (Exact)', 'Location', 'northeast');
    xlabel('t');
    ylabel('y(t)');
    title('RK4 Solution of 2nd-Order ODE (Euler-Cauchy Equation)');
    grid on;
    hold off;

    % Step 5: Display results in a formatted table
    fprintf('      t         Approximate        Exact            Error\n');
    fprintf('-----------------------------------------------------------------\n');
    for i = 1:n+1
        fprintf('%11.5f     %11.5f     %11.5f     %11.5f\n', t(i), u1(i), eu1(i), abs(eu1(i) - u1(i)));
    end
end

% Sub-function 1: Defines du1/dt = u2
function z1 = f1(t, u1, u2)
    z1 = u2;
end

% Sub-function 2: Defines du2/dt = (2/t)*u2 - (2/t^2)*u1 + t*ln(t)
function z2 = f2(t, u1, u2)
    z2 = (2/t)*u2 - (2/(t^2))*u1 + t*log(t);
end
```

### 3. Output Section

#### Numerical Output (Command Window)

Run `ode_system` in MATLAB and paste its actual output below.

```text
[Paste the actual MATLAB output here]
```

#### Graphical Output

Save your MATLAB figure as `figures/ode_system.png` and add it here.

![Problem 7: Second-Order IVP as a First-Order System (RK4)](figures/ode_system.png)

### 4. Hints

→ Set u1=y and u2=y prime -> rewrite as a first-order system -> apply system RK4 -> compare with exact solution and error.
