function [dlam_dx, dlam_du] = contact_gradients(xk, uk, lambda_all, meta, p, k)
%CONTACT_GRADIENTS Analytical relaxed-complementarity impulse Jacobians.
% Uses implicit differentiation per contact with
% d lambda / dz = -(A + rho*D)^(-1) * db/dz
% where D has normal row 1/lambda_n^2 and 0 tangential row.

nlam = numel(lambda_all);
dlam_dx = zeros(nlam, p.nx);
dlam_du = zeros(nlam, p.nu);

if nlam == 0
    return;
end

Minv = eye(p.nq)/p.m;
B = [eye(2); zeros(p.nq-2,2)];

for c = 1:numel(meta.contacts)
    id = 2*c-1:2*c;
    Jc = meta.contacts(c).J;

    A = Jc * Minv * Jc';
    ln = max(lambda_all(id(1)), p.lambda_eps);
    D = diag([1/(ln^2), 0]);
    K = A + p.rho_relax * D + 1e-8*eye(2);

    % b = [vn-vn_target; vt]
    jn = Jc(1,:);
    vt_row = Jc(2,:);
    vn_pre = jn * xk(p.nq+1:end);

    if vn_pre < 0
        db_dv_n = (1+p.e) * jn;   % vn - (-e*vn) = (1+e)vn
    else
        db_dv_n = jn;
    end
    db_dv_t = vt_row;
    db_dv = [db_dv_n; db_dv_t];

    dlam_dv = -K \ db_dv;
    dlam_dx(id, p.nq+1:end) = dlam_dv;

    if k == 1
        dv_du = Minv * B;
        db_du = db_dv * dv_du;
        dlam_du(id,:) = -K \ db_du;
    else
        dlam_du(id,:) = 0;
    end

    % q dependence ignored for simplicity in this minimal demo.
    %#ok<NASGU>
end
end
