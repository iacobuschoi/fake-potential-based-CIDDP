function [u, best] = ddp_optimize_u0(x0, u_init, pGoal, p)
%DDP_OPTIMIZE_U0 iLQR/DDP loop optimizing only impulse u0.

u = u_init;
reg = p.reg0;
best.cost = inf;

for it = 1:p.max_ddp_iters
    [X, Lambda, Meta, cost] = rollout(x0, u, pGoal, p);

    [Vx, Vxx] = terminal_derivatives(X(:,end), pGoal, p);
    Qu = zeros(p.nu,1); Quu = zeros(p.nu,p.nu); Qux = zeros(p.nu,p.nx);

    for k = p.N:-1:1
        xk = X(:,k);
        [fx, fu] = dynamics_linearization(xk, u, Lambda{k}, Meta{k}, p, k);
        [lx, lxx, lu, luu, lux] = stage_derivatives(k, u, p);

        Qx = lx + fx' * Vx;
        Qxx = lxx + fx' * Vxx * fx;

        if k == 1
            Qu = lu + fu' * Vx;
            Quu = luu + fu' * Vxx * fu + reg * eye(p.nu);
            Qux = lux + fu' * Vxx * fx;

            if min(eig((Quu+Quu')/2)) <= 1e-9
                reg = reg * p.reg_scale;
                continue;
            end

            d = -Quu \ Qu;
            K = -Quu \ Qux;

            Vx = Qx + K' * Quu * d + K' * Qu + Qux' * d;
            Vxx = Qxx + K' * Quu * K + K' * Qux + Qux' * K;
        else
            Vx = Qx;
            Vxx = Qxx;
        end

        Vxx = 0.5 * (Vxx + Vxx');
    end

    accepted = false;
    for a = 1:numel(p.line_search)
        aLS = p.line_search(a);
        u_trial = u + aLS * d;
        [Xn, Ln, Mn, cost_n] = rollout(x0, u_trial, pGoal, p);
        if cost_n < cost
            u = u_trial;
            accepted = true;
            break;
        end
    end

    if ~accepted
        reg = reg * p.reg_scale;
    else
        reg = max(reg / p.reg_scale, 1e-8);
    end

    if cost < best.cost
        best.cost = cost;
        best.u = u;
        best.X = X;
        best.Lambda = Lambda;
        best.Meta = Meta;
        p3 = X(5:6,end);
        best.final_err = norm(p3 - pGoal);
    end

    if norm(d) < p.tol_du
        break;
    end
end

if ~isfield(best,'u')
    [X, Lambda, Meta, cost] = rollout(x0, u, pGoal, p);
    best = struct('u',u,'X',X,'Lambda',{Lambda},'Meta',{Meta},'cost',cost,...
        'final_err', norm(X(5:6,end)-pGoal));
end

end

function [lx, lxx, lu, luu, lux] = stage_derivatives(k, u, p)
lx = zeros(p.nx,1);
lxx = zeros(p.nx,p.nx);
lux = zeros(p.nu,p.nx);
if k == 1
    lu = 2*p.w_u*u;
    luu = 2*p.w_u*eye(p.nu);
else
    lu = zeros(p.nu,1);
    luu = zeros(p.nu,p.nu);
end
end

function [Vx, Vxx] = terminal_derivatives(xN, pGoal, p)
Vx = zeros(p.nx,1);
Vxx = zeros(p.nx,p.nx);

idx_p3 = [5 6];
idx_v3 = p.nq + [5 6];

Vx(idx_p3) = 2*p.w_goal*(xN(idx_p3)-pGoal);
Vx(idx_v3) = 2*p.w_vel*xN(idx_v3);

Vxx(idx_p3,idx_p3) = 2*p.w_goal*eye(2);
Vxx(idx_v3,idx_v3) = 2*p.w_vel*eye(2);
end
