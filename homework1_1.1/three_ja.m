%% ------------------- 1R vs 2R vs 3-DOF SCARA Jacobi Control -------------------
clear; clc; close all;

%% ---------------- Common Parameters ----------------
L1 = 1; L2 = 0.8;
dt = 0.001; t = 0:dt:5;

%% ---------------- Reference Trajectories ----------------
% 1R Single Joint
theta_ref_1R = 0.5*sin(0.5*t);
x_ref_1R = L1*cos(theta_ref_1R);
y_ref_1R = L1*sin(theta_ref_1R);

% 2R Planar SCARA
x_ref_2R = 1 + 0.5*cos(0.5*t);
y_ref_2R = 0.5 + 0.5*sin(0.5*t);

% 3-DOF SCARA (R-R-P)
x_ref_3R = x_ref_2R;
y_ref_3R = y_ref_2R;
z_ref_3R = 0.2*sin(0.5*t);

%% ---------------- 1R PID ----------------
J = 0.01; B = 0.001; Kt = 0.05;
Kp = 80; Ki = 30; Kd = 2;

[theta_1R, omega_1R, x_act_1R, y_act_1R] = pid_2dof(theta_ref_1R, [], L1, 0, dt, J, B, Kp, Ki, Kd, Kt);

%% ---------------- 2R SCARA Jacobi Control ----------------
theta1 = 0; theta2 = 0;
x_act_2R = zeros(size(t)); y_act_2R = zeros(size(t));
Kp_end = 20;

for k = 2:length(t)
    x = L1*cos(theta1) + L2*cos(theta1+theta2);
    y = L1*sin(theta1) + L2*sin(theta1+theta2);
    e_vec = [x_ref_2R(k)-x; y_ref_2R(k)-y];
    
    J_mat = [-L1*sin(theta1)-L2*sin(theta1+theta2), -L2*sin(theta1+theta2);
              L1*cos(theta1)+L2*cos(theta1+theta2),  L2*cos(theta1+theta2)];
    
    dtheta = pinv(J_mat) * (Kp_end*e_vec);
    theta1 = theta1 + dtheta(1)*dt;
    theta2 = theta2 + dtheta(2)*dt;
    
    x_act_2R(k) = L1*cos(theta1) + L2*cos(theta1+theta2);
    y_act_2R(k) = L1*sin(theta1) + L2*sin(theta1+theta2);
end

%% ---------------- 3RRP SCARA Jacobi Control ----------------
theta1 = 0; theta2 = 0; z = 0;
x_act_3R = zeros(size(t)); y_act_3R = zeros(size(t)); z_act_3R = zeros(size(t));
Kp_end3 = 20;

for k = 2:length(t)
    x = L1*cos(theta1) + L2*cos(theta1+theta2);
    y = L1*sin(theta1) + L2*sin(theta1+theta2);
    z_curr = z;
    
    e_vec = [x_ref_3R(k)-x; y_ref_3R(k)-y; z_ref_3R(k)-z_curr];
    
    J_mat = [-L1*sin(theta1)-L2*sin(theta1+theta2), -L2*sin(theta1+theta2), 0;
              L1*cos(theta1)+L2*cos(theta1+theta2),  L2*cos(theta1+theta2), 0;
              0, 0, 1];
    
    dtheta = pinv(J_mat) * (Kp_end3*e_vec);
    
    theta1 = theta1 + dtheta(1)*dt;
    theta2 = theta2 + dtheta(2)*dt;
    z = z + dtheta(3)*dt;
    
    x_act_3R(k) = L1*cos(theta1) + L2*cos(theta1+theta2);
    y_act_3R(k) = L1*sin(theta1) + L2*sin(theta1+theta2);
    z_act_3R(k) = z;
end

%% ---------------- Position Errors ----------------
pos_error_1R = sqrt((x_act_1R - x_ref_1R).^2 + (y_act_1R - y_ref_1R).^2);
pos_error_2R = sqrt((x_act_2R - x_ref_2R).^2 + (y_act_2R - y_ref_2R).^2);
pos_error_3R = sqrt((x_act_3R - x_ref_3R).^2 + (y_act_3R - y_ref_3R).^2 + (z_act_3R - z_ref_3R).^2);

%% ---------------- Plot Comparison ----------------
figure;
plot(t, pos_error_1R,'r','LineWidth',1.5); hold on;
plot(t, pos_error_2R,'b','LineWidth',1.5);
plot(t, pos_error_3R,'g','LineWidth',1.5);
xlabel('Time (s)'); ylabel('Position Error (m)');
title('1R vs 2R vs 3RRP SCARA Position Error (雅可比逆控制)');
legend('1R Single Joint','2R Planar SCARA','3-DOF SCARA R-R-P');
grid on;

%% ---------------- PID Function ----------------
function [theta, omega, x_act, y_act] = pid_2dof(theta_ref1, theta_ref2, L1, L2, dt, J, B, Kp, Ki, Kd, Kt)
    N = length(theta_ref1);
    theta1 = zeros(1, N); omega1 = zeros(1, N);
    theta2 = zeros(1, N); omega2 = zeros(1, N);
    err1_int = 0; err2_int = 0; err1_prev = 0; err2_prev = 0;
    x_act = zeros(1, N); y_act = zeros(1, N);

    for k = 2:N
        e1 = theta_ref1(k) - theta1(k-1);
        err1_int = err1_int + e1*dt;
        dedt1 = (e1 - err1_prev)/dt;
        T1 = Kt*(Kp*e1 + Ki*err1_int + Kd*dedt1);
        domega1 = (T1 - B*omega1(k-1))/J;
        omega1(k) = omega1(k-1) + domega1*dt;
        theta1(k) = theta1(k-1) + omega1(k)*dt;
        err1_prev = e1;

        if ~isempty(theta_ref2)
            e2 = theta_ref2(k) - theta2(k-1);
            err2_int = err2_int + e2*dt;
            dedt2 = (e2 - err2_prev)/dt;
            T2 = Kt*(Kp*e2 + Ki*err2_int + Kd*dedt2);
            domega2 = (T2 - B*omega2(k-1))/J;
            omega2(k) = omega2(k-1) + domega2*dt;
            theta2(k) = theta2(k-1) + omega2(k)*dt;
            err2_prev = e2;

            x_act(k) = L1*cos(theta1(k)) + L2*cos(theta1(k)+theta2(k));
            y_act(k) = L1*sin(theta1(k)) + L2*sin(theta1(k)+theta2(k));
        else
            x_act(k) = L1*cos(theta1(k));
            y_act(k) = L1*sin(theta1(k));
        end
    end
    theta = theta1; omega = omega1;
end
