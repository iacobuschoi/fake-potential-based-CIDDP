function [lambda_all, meta] = contact_solve_step(q, v_pre, p)
%CONTACT_SOLVE_STEP Per-step frictional contact impulse solve (Gauss-Seidel).
% Inputs are positions q, pre-contact velocity v_pre.
% Returns stacked impulses lambda_all = [lambda_1; ...; lambda_nc], each 2x1
% with [normal; tangential].

pairs = [1 2; 1 3; 2 3];
P = reshape(q,2,3);
contacts = struct('i',{},'j',{},'n',{},'t',{},'g',{},'J',{},'approaching',{});

for idx = 1:size(pairs,1)
    i = pairs(idx,1); j = pairs(idx,2);
    d = P(:,j) - P(:,i);
    dist = norm(d);
    if dist < 1e-10
        n = [1;0];
    else
        n = d / dist;
    end
    t = [-n(2); n(1)];
    g = dist - 2*p.R;
    if g <= p.contact_buffer
        J = zeros(2, p.nq);
        J(1,2*i-1:2*i) = -n'; J(1,2*j-1:2*j) = n';
        J(2,2*i-1:2*i) = -t'; J(2,2*j-1:2*j) = t';
        vn = J(1,:) * v_pre;
        c = struct('i',i,'j',j,'n',n,'t',t,'g',g,'J',J,'approaching',vn<0);
        contacts(end+1) = c; %#ok<AGROW>
    end
end

nc = numel(contacts);
lambda_all = zeros(2*nc,1);
v = v_pre;
Minv = eye(p.nq) / p.m;

if nc == 0
    meta = struct('contacts',contacts,'Jall',zeros(0,p.nq));
    return;
end

for it = 1:p.gs_iters
    for c = 1:nc
        id = 2*c-1:2*c;
        Jc = contacts(c).J;
        rel = Jc * v;
        vn = rel(1); vt = rel(2);

        if contacts(c).approaching
            vn_target = -p.e * (Jc(1,:) * v_pre);
        else
            vn_target = 0;
        end

        wn = Jc(1,:) * Minv * Jc(1,:)';
        if wn < 1e-10
            continue;
        end

        dl_n = (vn_target - vn) / wn;
        l_n_old = lambda_all(id(1));
        l_n_new = max(0, l_n_old + dl_n);
        dl_n_applied = l_n_new - l_n_old;

        wt = Jc(2,:) * Minv * Jc(2,:)';
        if wt < 1e-10
            dl_t_applied = 0;
            l_t_new = 0;
        else
            dl_t = -vt / wt;
            l_t_old = lambda_all(id(2));
            l_t_trial = l_t_old + dl_t;
            lim = p.mu * l_n_new;
            l_t_new = min(max(l_t_trial, -lim), lim);
            dl_t_applied = l_t_new - l_t_old;
        end

        v = v + Minv * (Jc' * [dl_n_applied; dl_t_applied]);
        lambda_all(id) = [l_n_new; l_t_new];
    end
end

Jall = zeros(2*nc, p.nq);
for c = 1:nc
    Jall(2*c-1:2*c,:) = contacts(c).J;
end
meta = struct('contacts',contacts,'Jall',Jall);
end
