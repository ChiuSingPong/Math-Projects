n = 50;
A = diag(ones(n,1)) + diag(8*ones(n-1,1),1) + diag(2*ones(n-1,1),-1);

x_old = ones(n,1);
tol = 10^-2;
max_iter = 1000;

% --- Power Method ---

for k = 1:max_iter
    iter = iter + 1;
    x_new = A * x_old;

    mu1 = norm(x_new, inf); 
    
    x_new = x_new / mu1;
    
    % Check if converged
    if norm(x_new - x_old, inf) <= tol
        break;
    end
    x_old = x_new;
end

v = x_new; % Dominant eigenvector
lambda1 = mu1; % Dominant eigenvalue

fprintf('-------------------------------------\n');
fprintf('Largest eigenvalue: %.4f\n', lambda1);
fprintf('Iterations: %d\n', k);

% --- Wielandt Deflation ---
% Step 1: Find index i of the largest component of v
[~, i] = max(abs(v));

% Initialize the (n-1)x(n-1) matrix B
B = zeros(n-1, n-1);

% Steps 2, 3, and 4: Construct matrix B
% This logic maps the indices of A (omitting row/column i) into B
for k = 1:n-1
    for j = 1:n-1
        row_A = k; if k >= i, row_A = k + 1; end
        col_A = j; if j >= i, col_A = j + 1; end
        
        B(k,j) = A(row_A, col_A) - (v(row_A) / v(i)) * A(i, col_A);
    end
end

% Step 5: Power Method on B to find second eigenvalue (mu2)
x_b = ones(n-1, 1);
iter_b = 0;
while iter_b < max_iter
    iter_b = iter_b + 1;
    x_b_new = B * x_b;
    mu2 = norm(x_b_new, inf);
    x_b_new = x_b_new / mu2;
    
    if norm(x_b_new - x_b, inf) <= tol
        break;
    end
    x_b = x_b_new;
end

% Step 6-9: Reconstruct the full eigenvector w' from the (n-1) result
w_prime = zeros(n, 1);
for k = 1:i-1
    w_prime(k) = x_b(k);
end
w_prime(i) = 0;
for k = i+1:n
    w_prime(k) = x_b(k-1);
end

% Step 10: Compute the associated eigenvector u
u = zeros(n, 1);
% The term (1/v(i)) * row_i(A) * w_prime
sum_term = (A(i, :) * w_prime) / v(i);

for k = 1:n
    % u = (mu2 - lambda1)w' + (sum_term)v
    u(k) = (mu2 - lambda1) * w_prime(k) + v(k) * sum_term;
end

% Normalize for consistency
u = u / norm(u, inf);

fprintf('-------------------------------------\n');
fprintf('Second Eigenvalue: %.4f\n', mu2);
fprintf('Iterations: %d\n', iter_b);
fprintf('-------------------------------------\n');