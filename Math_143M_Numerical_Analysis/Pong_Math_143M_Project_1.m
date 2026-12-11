clc; clear;

for n = [5 11 12 13]

    fprintf('\n============================\n');
    fprintf('Case n = %d\n',n);

    H = hilb(n);
    x_exact = ones(n,1);
    b = H*x_exact;

    [x, mults, divs] = ge_nopivot(H,b);

    err = x_exact - x;

    fprintf('Computed solution x* = \n');
    disp(round(x,4))

    fprintf('Error vector = \n');
    disp(round(err,4))

    fprintf('Infinity norm of the error = %10.4e\n',norm(err,inf));
    fprintf('Euclidean norm of the error = %10.4e\n',norm(err,2));

    fprintf('Number of multiplications (program) = %d\n',mults);
    fprintf('Number of divisions (program) = %d\n',divs);

    mult_formula = n*(n-1)*(2*n-1)/6 + n*(n-1)/2;
    fprintf('Number of multiplications (formula) = %d\n',mult_formula);

end

function [x, mults, divs] = ge_nopivot(A,b)

A = double(A);
b = double(b);

n = length(b);

mults = 0;
divs  = 0;

% Forward elimination
for k = 1:n-1
    for i = k+1:n
        m = A(i,k)/A(k,k);
        divs = divs + 1;

        for j = k:n
            A(i,j) = A(i,j) - m*A(k,j);
            mults = mults + 1;
        end

        b(i) = b(i) - m*b(k);
        mults = mults + 1;
    end
end

% Back substitution
x = zeros(n,1);

for i = n:-1:1
    s = 0.0;
    for j = i+1:n
        s = s + A(i,j)*x(j);
        mults = mults + 1;
    end
    x(i) = (b(i)-s)/A(i,i);
    divs = divs + 1;
end

end