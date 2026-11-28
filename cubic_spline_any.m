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