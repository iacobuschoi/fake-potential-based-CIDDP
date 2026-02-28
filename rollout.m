function [X, Lambda, Meta, total_cost, info] = rollout(x0, u0, pGoal, p)
%ROLLOUT Forward simulation with one control impulse at k=1.
% Dynamics:
%   v+ = v + M^{-1}( B*u_k + F_art*dt + J^T lambda )
%   q+ = q + dt*v+

X = zeros(p.nx, p.N+1);
X(:,1) = x0;
Lambda = cell(p.N,1);
Meta = cell(p.N,1);

total_cost = p.w_u * (u0' * u0);
info.contact12 = false(p.N,1);
info.contact23 = false(p.N,1);

Minv = eye(p.nq)/p.m;
B = [eye(2); zeros(p.nq-2,2)];

for k = 1:p.N
    q = X(1:p.nq,k);
    v = X(p.nq+1:end,k);

    if k == 1
        uk = u0;
    else
        uk = [0;0];
    end

    [Fart, ~] = artificial_potential_force(q, p);
    v_pre = v + Minv * (B*uk + Fart*p.dt);

    try
        [lambda_all, meta] = contact_solve_step(q, v_pre, p);
    catch
        lambda_all = [];
        meta = struct('contacts',[],'Jall',zeros(0,p.nq));
    end

    if isempty(lambda_all)
        dv_c = zeros(p.nq,1);
    else
        dv_c = Minv * (meta.Jall' * lambda_all);
    end

    v_next = v_pre + dv_c;
    q_next = q + p.dt * v_next;

    X(:,k+1) = [q_next; v_next];
    Lambda{k} = lambda_all;
    Meta{k} = meta;

    for c = 1:numel(meta.contacts)
        pair = sort([meta.contacts(c).i, meta.contacts(c).j]);
        if isequal(pair, [1 2]); info.contact12(k) = true; end
        if isequal(pair, [2 3]); info.contact23(k) = true; end
    end

    total_cost = total_cost + penetration_soft_penalty(q_next, p);
end

p3N = X(5:6,end);
v3N = X(p.nq+5:p.nq+6,end);
terminal = p.w_goal * sum((p3N-pGoal).^2) + p.w_vel * sum(v3N.^2);
total_cost = total_cost + terminal;

end

function c = penetration_soft_penalty(q, p)
P = reshape(q,2,3);
pairs = [1 2; 1 3; 2 3];
c = 0;
for i = 1:size(pairs,1)
    a = pairs(i,1); b = pairs(i,2);
    g = norm(P(:,a)-P(:,b)) - 2*p.R;
    pen = max(0, -g-0.01);
    c = c + p.w_pen * pen^2;
end
end
