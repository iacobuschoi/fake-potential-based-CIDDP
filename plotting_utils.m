function plotting_utils(X, pGoal, p, info)
%PLOTTING_UTILS Plot planar trajectories and contact timelines.

figure;
subplot(1,2,1); hold on; grid on; axis equal;
q = X(1:p.nq,:);
P1 = q(1:2,:); P2 = q(3:4,:); P3 = q(5:6,:);
plot(P1(1,:), P1(2,:), 'r-', 'LineWidth', 1.8);
plot(P2(1,:), P2(2,:), 'g-', 'LineWidth', 1.8);
plot(P3(1,:), P3(2,:), 'b-', 'LineWidth', 1.8);
plot(P1(1,1), P1(2,1), 'ro', 'MarkerFaceColor','r');
plot(P2(1,1), P2(2,1), 'go', 'MarkerFaceColor','g');
plot(P3(1,1), P3(2,1), 'bo', 'MarkerFaceColor','b');
plot(pGoal(1), pGoal(2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor','y');
legend({'ball1','ball2','ball3','b1 start','b2 start','b3 start','target'}, 'Location','best');
xlim(p.world_lim(1:2)); ylim(p.world_lim(3:4));
title('Trajectories');

subplot(1,2,2); hold on; grid on;
stairs(info.contact12,'r','LineWidth',1.6);
stairs(info.contact23,'b','LineWidth',1.6);
ylim([-0.1, 1.1]);
xlabel('time step'); ylabel('contact detected');
legend('pair(1,2)','pair(2,3)','Location','best');
title('Chain contact indicators');
end
