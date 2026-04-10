function [x, iter, relres_list, flag] = my_cg(A, b, x0, tol, maxit)
% simple CG method (written in my own style)

% initial guess
x = x0;

% initial residual
r = b - A*x;

% first search direction
p = r;

% norm of b (for relative residual)
b_norm = norm(b);

% store residuals
relres_list = [];

% first residual
relres = norm(r) / b_norm;
relres_list = [relres_list; relres];

% if already small enough
if relres < tol
    iter = 0;
    flag = 0;
    return;
end

% main loop
for k = 1:maxit

    % compute A*p
    Ap = A * p;

    % step size
    alpha = (r' * r) / (p' * Ap);

    % update solution
    x = x + alpha * p;

    % update residual
    r_new = r - alpha * Ap;

    % compute new residual norm
    relres = norm(r_new) / b_norm;
    relres_list = [relres_list; relres];

    % check convergence
    if relres < tol
        iter = k;
        flag = 0;
        return;
    end

    % beta
    beta = (r_new' * r_new) / (r' * r);

    % update direction
    p = r_new + beta * p;

    % update r
    r = r_new;

end

% if not converged
iter = maxit;
flag = 1;

end