function [F, V] = artificial_potential_force(q, p)
%ARTIFICIAL_POTENTIAL_FORCE Short-range attractive artificial potential.
% V = sum phi(g_ij), g_ij = ||pi-pj|| - 2R, active for 0<g<r_a.

P = reshape(q,2,3);
F = zeros(p.nq,1);
V = 0;
pairs = [1 2; 1 3; 2 3];

for k = 1:size(pairs,1)
    i = pairs(k,1); j = pairs(k,2);
    d = P(:,j)-P(:,i);
    dist = norm(d);
    if dist < 1e-10
        continue;
    end
    n = d/dist;
    g = dist - 2*p.R;

    if g > 0 && g < p.r_a
        s = (p.r_a - g)/p.r_a;   % in (0,1)
        phi = s^3;
        dphi_dg = -3*(s^2)/p.r_a;
        dV_dpi = dphi_dg * (-n);
        dV_dpj = dphi_dg * ( n);

        F(2*i-1:2*i) = F(2*i-1:2*i) - p.alpha * dV_dpi;
        F(2*j-1:2*j) = F(2*j-1:2*j) - p.alpha * dV_dpj;
        V = V + p.alpha * phi;
    end
end
end
