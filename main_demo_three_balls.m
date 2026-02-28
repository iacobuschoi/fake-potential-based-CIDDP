function main_demo_three_balls()
%MAIN_DEMO_THREE_BALLS Minimal contact-implicit DDP demo with continuation.
% Implements 3 planar balls, frictional impacts, and DDP over one initial
% impulse u0 (applied to ball1 at k=0).

clc;
rng(0);
p = params();

nSeeds = 10;
success = 0;

for s = 1:nSeeds
    rng(s);
    [q0, pGoal] = sample_problem(p);
    x0 = [q0; zeros(p.nq,1)];

    u0 = [0; 0]; % warm-start decision variable
    best = struct();

    fprintf('\n=== Seed %d ===\n', s);
    fprintf('Initial positions: b1=(%.2f,%.2f), b2=(%.2f,%.2f), b3=(%.2f,%.2f)\n', q0);
    fprintf('Target for ball3: (%.2f, %.2f)\n', pGoal(1), pGoal(2));

    for a = 1:numel(p.alpha_schedule)
        p.alpha = p.alpha_schedule(a);
        [u0, sol] = ddp_optimize_u0(x0, u0, pGoal, p);
        best = sol; %#ok<NASGU>
        fprintf('  alpha=%.3f -> cost %.3f, u0=(%.3f, %.3f), err=%.3f\n', ...
            p.alpha, sol.cost, u0(1), u0(2), sol.final_err);
    end

    p.alpha = 0;
    [X, Lambda, meta, cost, info] = rollout(x0, u0, pGoal, p);
    final_p3 = X(5:6,end);
    final_err = norm(final_p3 - pGoal);

    c12 = any(info.contact12);
    c23 = any(info.contact23);
    chainOccurred = c12 && c23;

    fprintf('Optimized u0: [%.4f, %.4f]\n', u0(1), u0(2));
    fprintf('Final p3: [%.4f, %.4f], final error=%.4f\n', final_p3(1), final_p3(2), final_err);
    fprintf('Chain contacts occurred (1-2 and 2-3): %d\n', chainOccurred);

    if final_err < p.success_thresh
        success = success + 1;
    end

    if s == 1
        plotting_utils(X, pGoal, p, info);
        title(sprintf('Seed %d trajectory (final err=%.3f)', s, final_err));
    end
end

fprintf('\nSuccess rate: %d / %d (threshold %.2f)\n', success, nSeeds, p.success_thresh);

end

function [q0, pGoal] = sample_problem(p)
% Non-overlapping random positions for 3 balls.
valid = false;
while ~valid
    q0 = [ -2 + rand(); -1 + 2*rand(); ... % ball1
           -0.3 + 0.6*rand(); -0.8 + 1.6*rand(); ... % ball2
            0.9 + 0.8*rand(); -0.6 + 1.2*rand() ]; % ball3
    P = reshape(q0, 2, 3);
    valid = true;
    for i = 1:3
        for j = i+1:3
            if norm(P(:,i)-P(:,j)) <= 2*p.R + 0.05
                valid = false;
            end
        end
    end
end
pGoal = [2.2; 0.4 + 0.6*(rand()-0.5)];
end
