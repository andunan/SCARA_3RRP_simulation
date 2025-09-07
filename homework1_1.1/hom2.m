%% ------------------- 1R vs 2R SCARA Position Error Comparison -------------------
clear; clc; close all;

%% ---------------- Common Parameters ----------------
L1 = 1; L2 = 0.8;
J = 0.01; B = 0.001; Kt = 0.05;
Kp = 80; Ki = 30; Kd = 2;
dt = 0.001; t = 0:dt:5;

%% ---------------- Reference Trajectories ----------------
% 1R Single Joint
theta_ref_1R = 0.5*sin(0.5*t);
x_ref_1R = L1*cos(theta_ref_1R);
y_ref_1R = L1*sin(theta_ref_1R);

% 2R Planar SCARA
x_ref_2R = 1 + 0.5*cos(0.5*t);
y_ref_2R = 0.5 + 0.5*sin(0.5*t);

%% ---------------- Inverse Kinematics for 2R ----------------
theta1_ref_2R = zeros(size(t));
theta2_ref_2R = zeros(size(t));

for k = 1:length(t)
    c2 = (x_ref_2R(k)^2 + y_ref_2R(k)^2 - L1^2 - L2^2)/(2*L1*L2);
    c2 = max(min(c2,1),-1); 
    s2 = sqrt(1 - c2^2);
    
    th2_1 = atan2(s2, c2); th2_2 = atan2(-s2, c2);
    th1_1 = atan2(y_ref_2R(k), x_ref_2R(k)) - atan2(L2*s2, L1+L2*c2);
    th1_2 = atan2(y_ref_2R(k), x_ref_2R(k)) - atan2(-L2*s2, L1+L2*c2);
    
    if k == 1
        theta1_ref_2R(k) = th1_1; theta2_ref_2R(k) = th2_1;
    else
        if norm([th1_1-theta1_ref_2R(k-1), th2_1-theta2_ref_2R(k-1)]) < ...
           norm([th1_2-theta1_ref_2R(k-1), th2_2-theta2_ref_2R(k-1)])
            theta1_ref_2R(k) = th1_1; theta2_ref_2R(k) = th2_1;
        else
            theta1_ref_2R(k) = th1_2; theta2_ref_2R(k) = th2_2;
        end
    end
end

%% ---------------- Run Simulations ----------------
[theta_1R, omega_1R, x_act_1R, y_act_1R] = pid_2dof(theta_ref_1R, [], L1, 0, dt, J, B, Kp, Ki, Kd, Kt);
[theta_2R, omega_2R, x_act_2R, y_act_2R] = pid_2dof(theta1_ref_2R, theta2_ref_2R, L1, L2, dt, J, B, Kp, Ki, Kd, Kt);

%% ---------------- Position Errors ----------------
pos_error_1R = sqrt((x_act_1R - x_ref_1R).^2 + (y_act_1R - y_ref_1R).^2);
pos_error_2R = sqrt((x_act_2R - x_ref_2R).^2 + (y_act_2R - y_ref_2R).^2);

%% ---------------- Plot Comparison ----------------
figure;
plot(t, pos_error_1R, 'r','LineWidth',1.5); hold on;
plot(t, pos_error_2R, 'b','LineWidth',1.5);
xlabel('Time (s)'); ylabel('Position Error (m)');
title('1R vs 2R SCARA Position Error Comparison');
legend('1R Single Joint','2R Planar SCARA');
grid on;

%% ---------------- Error Metrics ----------------
fprintf('Max Error 1R: %.4f m\n', max(pos_error_1R));
fprintf('Max Error 2R: %.4f m\n', max(pos_error_2R));
fprintf('RMS Error 1R: %.4f m\n', sqrt(mean(pos_error_1R.^2)));
fprintf('RMS Error 2R: %.4f m\n', sqrt(mean(pos_error_2R.^2)));

%% ---------------- PID Function ----------------
function [theta, omega, x_act, y_act] = pid_2dof(theta_ref1, theta_ref2, L1, L2, dt, J, B, Kp, Ki, Kd, Kt)
    N = length(theta_ref1);
    theta1 = zeros(1, N); omega1 = zeros(1, N);
    theta2 = zeros(1, N); omega2 = zeros(1, N);
    err1_int = 0; err2_int = 0; err1_prev = 0; err2_prev = 0;
    x_act = zeros(1, N); y_act = zeros(1, N);

    for k = 2:N
        % Joint 1
        e1 = theta_ref1(k) - theta1(k-1);
        err1_int = err1_int + e1*dt;
        dedt1 = (e1 - err1_prev)/dt;
        T1 = Kt*(Kp*e1 + Ki*err1_int + Kd*dedt1);
        domega1 = (T1 - B*omega1(k-1))/J;
        omega1(k) = omega1(k-1) + domega1*dt;
        theta1(k) = theta1(k-1) + omega1(k)*dt;
        err1_prev = e1;

        if ~isempty(theta_ref2)
            % Joint 2
            e2 = theta_ref2(k) - theta2(k-1);
            err2_int = err2_int + e2*dt;
            dedt2 = (e2 - err2_prev)/dt;
            T2 = Kt*(Kp*e2 + Ki*err2_int + Kd*dedt2);
            domega2 = (T2 - B*omega2(k-1))/J;
            omega2(k) = omega2(k-1) + domega2*dt;
            theta2(k) = theta2(k-1) + omega2(k)*dt;
            err2_prev = e2;

            % Forward kinematics 2R
            x_act(k) = L1*cos(theta1(k)) + L2*cos(theta1(k)+theta2(k));
            y_act(k) = L1*sin(theta1(k)) + L2*sin(theta1(k)+theta2(k));
        else
            % Forward kinematics 1R
            x_act(k) = L1*cos(theta1(k));
            y_act(k) = L1*sin(theta1(k));
        end
    end

    % Assign outputs
    theta = theta1;
    omega = omega1;
end
