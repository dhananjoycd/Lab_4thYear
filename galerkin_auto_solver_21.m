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