function p = params()
%PARAMS Parameter pack for 3-ball contact-implicit DDP demo.

p.nBalls = 3;
p.dim = 2;
p.nq = p.nBalls * p.dim;
p.nx = 2 * p.nq;
p.nu = 2;

% Physics
p.m = 1.0;
p.R = 0.25;
p.mu = 0.6;
p.e = 1.0;                 % perfectly elastic normal restitution
p.dt = 0.03;
p.N = 70;                  % horizon steps
p.contact_buffer = 0.12;
p.gs_iters = 8;

% Relaxed complementarity gradient
p.rho_relax = 5e-2;
p.lambda_eps = 1e-5;

% Artificial potential continuation (alpha fixed per outer solve)
p.alpha0 = 1.0;
p.alpha_schedule = [1.0, 0.3, 0.1, 0.03, 0.0] * p.alpha0;
p.r_a = 0.9;

% Cost weights
p.w_goal = 300;
p.w_vel = 15;
p.w_u = 0.5;
p.w_pen = 50;

% DDP settings
p.max_ddp_iters = 30;
p.reg0 = 1e-4;
p.reg_scale = 10;
p.tol_du = 1e-4;
p.line_search = [1.0, 0.5, 0.25, 0.1, 0.05];

% Success check
p.success_thresh = 0.2;

% plotting
p.world_lim = [-3, 3, -3, 3];
end
