% Data Preparation
data = [
    -3.14159265358979,  0.00000000000000;
    -2.81089869005402, -0.43702230525987;
    -2.48020472651826, -0.78170987707147;
    -2.14951076298249, -0.85207605602719;
    -1.81881679944672, -0.52335935447908;
    -1.48812283591095,  0.22121102681686;
    -1.15742887237519,  1.27130734031775;
    -0.82673490883942,  2.41089249371528;
    -0.49604094530365,  3.37539264122665;
    -0.16534698176788,  3.92749194128624;
     0.16534698176788,  3.92749194128624;
     0.49604094530365,  3.37539264122665;
     0.82673490883942,  2.41089249371528;
     1.15742887237519,  1.27130734031775;
     1.48812283591095,  0.22121102681686;
     1.81881679944672, -0.52335935447908;
     2.14951076298249, -0.85207605602719;
     2.48020472651826, -0.78170987707147;
     2.81089869005402, -0.43702230525987;
     3.14159265358979,  0.00000000000000
];

x = data(:,1);
y = data(:,2);
x_fine = linspace(min(x), max(x), 200);

%% Part-I: 4th Degree Polynomial
% P4(x) = a0 + a1*x + a2*x^2 + a3*x^3 + a4*x^4
p_coeffs = polyfit(x, y, 4);
% polyfit returns [a4, a3, a2, a1, a0]
a4 = p_coeffs(1); a3 = p_coeffs(2); a2 = p_coeffs(3); a1 = p_coeffs(4); a0 = p_coeffs(5);

fprintf('Part-I Coefficients (rounded to 4 decimals):\n');
fprintf('a0 = %.4f, a1 = %.4f, a2 = %.4f, a3 = %.4f, a4 = %.4f\n\n', a0, a1, a2, a3, a4);

%% Part-II: Trig Polynomial
% S3(x) = a0/2 + a1*Cos(x) + a2*Cos(2x) + a3*Cos(3x) + b1*Sin(x) + b2*Sin(2x)
% Construct the Design Matrix
A = [ones(size(x)), cos(x), cos(2*x), cos(3*x), sin(x), sin(2*x)];
trig_coeffs = A \ y; % Solve Normal Equations using backslash

a0_2 = trig_coeffs(1); % This is a0/2
ta1 = trig_coeffs(2); ta2 = trig_coeffs(3); ta3 = trig_coeffs(4);
tb1 = trig_coeffs(5); tb2 = trig_coeffs(6);

fprintf('Part-II Coefficients (rounded to 4 decimals):\n');
fprintf('a0/2 = %.4f, a1 = %.4f, a2 = %.4f, a3 = %.4f, b1 = %.4f, b2 = %.4f\n', ...
    a0_2, ta1, ta2, ta3, tb1, tb2);

%% Plotting
figure;
% Subplot for Part-I
subplot(2,1,1);
plot(x, y, 'ro', 'MarkerFaceColor', 'r'); hold on;
plot(x_fine, polyval(p_coeffs, x_fine), 'b-', 'LineWidth', 1.5);
title('Part-I: 4th Degree Polynomial Fit');
xlabel('x'); ylabel('y');
legend('Data Points', 'P_4(x)'); grid on;

% Subplot for Part-II
subplot(2,1,2);
plot(x, y, 'ro', 'MarkerFaceColor', 'r'); hold on;
S3_fine = a0_2 + ta1*cos(x_fine) + ta2*cos(2*x_fine) + ta3*cos(3*x_fine) + ...
          tb1*sin(x_fine) + tb2*sin(2*x_fine);
plot(x_fine, S3_fine, 'g-', 'LineWidth', 1.5);
title('Part-II: Trig Polynomial Fit');
xlabel('x'); ylabel('y');
legend('Data Points', 'S_3(x)'); grid on;