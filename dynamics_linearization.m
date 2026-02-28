function [fx, fu] = dynamics_linearization(xk, u0, lambda_k, meta_k, p, k)
%DYNAMICS_LINEARIZATION First-order dynamics Jacobians including d lambda / dz.

Minv = eye(p.nq)/p.m;
B = [eye(2); zeros(p.nq-2,2)];
q = xk(1:p.nq);

% Artificial force Jacobian via finite-difference (small and robust).
dF_dq = zeros(p.nq, p.nq);
h = 1e-6;
[F0,~] = artificial_potential_force(q,p);
for i = 1:p.nq
    dq = zeros(p.nq,1); dq(i)=h;
    [Fp,~] = artificial_potential_force(q+dq,p);
    dF_dq(:,i) = (Fp-F0)/h;
end

[dlam_dx, dlam_du] = contact_gradients(xk, u0, lambda_k, meta_k, p, k);

if isempty(lambda_k)
    Jall = zeros(0,p.nq);
else
    Jall = meta_k.Jall;
end

dvdx = zeros(p.nq,p.nx);
dvdx(:,1:p.nq) = Minv * (dF_dq * p.dt);
if ~isempty(lambda_k)
    dvdx = dvdx + Minv * (Jall' * dlam_dx);
end
dvdx(:,p.nq+1:end) = dvdx(:,p.nq+1:end) + eye(p.nq);

if k == 1
    dvdu = Minv * B;
    if ~isempty(lambda_k)
        dvdu = dvdu + Minv * (Jall' * dlam_du);
    end
else
    dvdu = zeros(p.nq,p.nu);
end

fx = zeros(p.nx,p.nx);
fx(1:p.nq,1:p.nq) = eye(p.nq);
fx(1:p.nq,:) = fx(1:p.nq,:) + p.dt * dvdx;
fx(p.nq+1:end,:) = dvdx;

fu = zeros(p.nx,p.nu);
fu(1:p.nq,:) = p.dt * dvdu;
fu(p.nq+1:end,:) = dvdu;

end
