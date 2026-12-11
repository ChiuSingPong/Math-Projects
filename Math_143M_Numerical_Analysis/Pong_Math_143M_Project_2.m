clear
clc

n = 20;
H = hilb(n);
b = sum(H,2);

x0 = zeros(n,1);

%% ---------------------------
%% Conjugate Gradient Method
%% ---------------------------

x = x0;
r = H*x - b;
v = -r;

for k = 1:75
    
    t = -(r'*v)/(v'*H*v);
    x = x + t*v;
    
    r = H*x - b;
    
    if norm(r,inf) < 1e-3
        break
    end
    
    v = -r;
    
end

disp('Conjugate Gradient Solution:')
disp(x)
disp('Iterations:')
disp(k)

%% ---------------------------
%% Jacobi Method
%% ---------------------------

D = diag(diag(H));
L = tril(H,-1);
U = triu(H,1);

T = -inv(D)*(L+U);
c = inv(D)*b;

xold = x0;

for k = 1:75
    
    xnew = T*xold + c;
    
    r = H*xnew - b;
    
    if norm(r,inf) < 1e-3
        break
    end
    
    xold = xnew;
    
end

disp('Jacobi Solution:')
disp(xnew)
disp('Iterations:')
disp(k)