%% ------------------- 1R vs 2R SCARA Jacobi Comparison -------------------
clear; clc; close all;

%% ---------------- Common Parameters ----------------
L1 = 1;          % Link length 1 (m)
L2 = 0.8;        % Link length 2 (m)
dt = 0.001;      % Time step (s)
t = 0:dt:5;      % Time vector (0 to 5 seconds)

%% ---------------- Reference Trajectories ----------------
% 1R Single Joint
theta_ref_1R = 0.5*sin(0.5*t);   % 生成一个简单的正弦关节轨迹
x_ref_1R = L1*cos(theta_ref_1R); % Reference X position
y_ref_1R = L1*sin(theta_ref_1R); % Reference Y position 通过正运动学计算末端期望的 XY 位置

% 2R Planar SCARA
x_ref_2R = 1 + 0.5*cos(0.5*t);   % Reference X trajectory (circular path)
y_ref_2R = 0.5 + 0.5*sin(0.5*t); % Reference Y trajectory (circular path) 直接生成末端执行器在任务空间（笛卡尔空间）的圆形轨迹

% --- reference velocity (task space) for feedforward ---
dx_ref_2R = [diff(x_ref_2R)/dt, 0];
dy_ref_2R = [diff(y_ref_2R)/dt, 0]; % 计算参考速度用于前馈控制，提升跟踪性能

%% ---------------- 1R PID Simulation ----------------
% Motor parameters
J = 0.01;        % Moment of inertia (kg·m²)
B = 0.001;       % Damping coefficient
Kt = 0.05;       % Torque constant

% PID gains (position loop in joint space)
Kp = 1000;         % Proportional gain
Ki = 30;         % Integral gain
Kd = 200;          % Derivative gain 微调 减小单关节位置误差

% Run PID simulation for 1DOF system (returns actual XY for 1R)
[theta_1R, omega_1R, x_act_1R, y_act_1R] = pid_2dof(theta_ref_1R, [], L1, 0, dt, J, B, Kp, Ki, Kd, Kt);

%% ---------------- 2R SCARA Jacobian + Velocity Loop + Motor Dynamics ----------------
% Motor (joint) dyn. (can be same as 1R for fairness)
Jm = 0.01;         % motor inertia (per joint)
Bm = 0.001;        % viscous damping (per joint)
Kt2 = 0.05;        % torque constant (per joint) -- keep same as 1R for fair compare

% Task-space outer loop gains (EE position control)
Kp_end = 12;          % 原来 8，可先用 12（稳定后可再升）
Ki_end = 4;           % （你已添加）任务空间积分增益
E_INT_LIM = 0.6;      % 积分限幅放宽一些（原0.2 → 0.6）
LEAK = 0.1;           % 新增：积分泄放系数（1/s），防慢性偏置，0.05~0.2均可

% Velocity-loop PID gains (joint level)
Kp_v = 8;             % 原来 6，可适度提高
Ki_v = 0;
Kd_v = 0;

% Damped pseudoinverse
lambda = 0.12;


% Saturations (keep system in a realistic range, adjust as needed)
OMEGA_DES_LIM = 8;     % |desired joint speed| limit [rad/s]
TAU_LIM       = 4;     % |torque| limit [N·m]

% ---- Init joint state at IK of the first reference EE point (reduces initial jump)
x0 = x_ref_2R(1);  y0 = y_ref_2R(1);
c2 = (x0^2 + y0^2 - L1^2 - L2^2)/(2*L1*L2); c2 = max(min(c2,1),-1);
s2 = sqrt(1 - c2^2);
th2 = atan2(s2, c2);                         % choose elbow-down (or up if you prefer)
th1 = atan2(y0, x0) - atan2(L2*s2, L1 + L2*c2);

theta1 = th1;  theta2 = th2;                 % actual joint position
omega1 = 0;     omega2 = 0;                  % actual joint velocity
e1_v_int = 0;  e2_v_int = 0;                 % velocity error integrators
e1_v_prev = 0; e2_v_prev = 0;                % for derivative (if used later)
% ---- Outer-loop (task space) integral state
e_int = [0; 0];   % 累积的末端位置误差积分 [ex_int; ey_int]


% Arrays for logging
x_act_2R = zeros(size(t));
y_act_2R = zeros(size(t));
theta1_log = zeros(size(t));
theta2_log = zeros(size(t));
omega1_log = zeros(size(t));
omega2_log = zeros(size(t));

% Save initial actual EE pos
x_act_2R(1) = L1*cos(theta1) + L2*cos(theta1 + theta2);
y_act_2R(1) = L1*sin(theta1) + L2*sin(theta1 + theta2);
theta1_log(1) = theta1; theta2_log(1) = theta2;
omega1_log(1) = omega1; omega2_log(1) = omega2;

for k = 2:length(t)
    % Current EE position
    x = L1*cos(theta1) + L2*cos(theta1 + theta2);
    y = L1*sin(theta1) + L2*sin(theta1 + theta2);

    % Task-space position error
    ex = x_ref_2R(k) - x;
    ey = y_ref_2R(k) - y;
    e_vec = [ex; ey];

    % --- 任务空间外环：误差积分（带泄放） + 前馈速度 ---
    % 积分：leaky integral（避免慢性偏置），再做限幅
    e_int = (1 - LEAK*dt) * e_int + e_vec*dt;
    e_int = max(min(e_int, E_INT_LIM), -E_INT_LIM);
    
    % 参考末端速度前馈（减少相位滞后）
    v_ref = [dx_ref_2R(k); dy_ref_2R(k)];

    % 任务空间控制律：v_task = v_ref + Kp*e + Ki*∫e
    v_task = v_ref + Kp_end*e_vec + Ki_end*e_int;

    % Jacobian 与阻尼伪逆
    J_mat = [-L1*sin(theta1) - L2*sin(theta1 + theta2), -L2*sin(theta1 + theta2);
              L1*cos(theta1) + L2*cos(theta1 + theta2),  L2*cos(theta1 + theta2)];
    JtJ = J_mat.' * J_mat;
    J_pinv_damped = (JtJ + (lambda^2)*eye(2)) \ (J_mat.');

    % 期望关节速度（再限幅）
    omega_des = J_pinv_damped * v_task;
    omega_des = max(min(omega_des, OMEGA_DES_LIM), -OMEGA_DES_LIM);



    % Saturate desired speeds
    omega_des = max(min(omega_des, OMEGA_DES_LIM), -OMEGA_DES_LIM);

    % Velocity tracking error (per joint)
    e1_v = omega_des(1) - omega1;
    e2_v = omega_des(2) - omega2;

    % (Optional) integrate velocity error for PI
    e1_v_int = e1_v_int + e1_v*dt;
    e2_v_int = e2_v_int + e2_v*dt;

    % Velocity-loop controller -> torque command (per joint)
    tau1 = Kt2 * (Kp_v*e1_v + Ki_v*e1_v_int + Kd_v*(e1_v - e1_v_prev)/dt);
    tau2 = Kt2 * (Kp_v*e2_v + Ki_v*e2_v_int + Kd_v*(e2_v - e2_v_prev)/dt);

    % Saturate torques
    tau1 = max(min(tau1, TAU_LIM), -TAU_LIM);
    tau2 = max(min(tau2, TAU_LIM), -TAU_LIM);

    % Motor dynamics
    alpha1 = (tau1 - Bm*omega1) / Jm;   % joint 1 angular acceleration
    alpha2 = (tau2 - Bm*omega2) / Jm;   % joint 2 angular acceleration

    % Integrate to get new states
    omega1 = omega1 + alpha1*dt;   theta1 = theta1 + omega1*dt;
    omega2 = omega2 + alpha2*dt;   theta2 = theta2 + omega2*dt;

    % Keep logs
    e1_v_prev = e1_v; e2_v_prev = e2_v;
    x_act_2R(k) = L1*cos(theta1) + L2*cos(theta1 + theta2);
    y_act_2R(k) = L1*sin(theta1) + L2*sin(theta1 + theta2);
    theta1_log(k) = theta1; theta2_log(k) = theta2;
    omega1_log(k) = omega1; omega2_log(k) = omega2;
end

%% ---------------- Position Errors Calculation ----------------
% Fix first sample (already set for 1R in pid_2dof), compute errors
pos_error_1R = sqrt((x_act_1R - x_ref_1R).^2 + (y_act_1R - y_ref_1R).^2);
pos_error_2R = sqrt((x_act_2R - x_ref_2R).^2 + (y_act_2R - y_ref_2R).^2); % 计算位置误差

% Skip the first sample when reporting metrics to avoid init bias
idx = 2:length(t);

%% ---------------- Plot Comparison (m, tick in 10^-3) ----------------
figure;
plot(t, pos_error_1R,'r','LineWidth',1.5); hold on;
plot(t, pos_error_2R,'b','LineWidth',1.5);
xlabel('Time (s)');
ylabel('Position Error (m)');
title('1R vs 2R SCARA Position Error');
legend('1R Single Joint (PID Dyn.)','2R SCARA (Jacobian+Vel. Loop+Dyn.)');
grid on;

% 设置纵轴刻度为 10^-3
% 自动选择合理的刻度范围
yticks_auto = linspace(0, max([pos_error_1R pos_error_2R]), 7); % 7 个刻度
yticks(yticks_auto);
yticklabels(arrayfun(@(x) sprintf('%.1f×10^{-3}', x*1e3), yticks_auto, 'UniformOutput', false));

%% ---------------- Error Metrics ----------------
fprintf('Max Error 1R: %.4f m\n', max(pos_error_1R(idx)));
fprintf('Max Error 2R: %.4f m\n', max(pos_error_2R(idx)));
fprintf('RMS Error 1R: %.4f m\n', sqrt(mean(pos_error_1R(idx).^2)));
fprintf('RMS Error 2R: %.4f m\n', sqrt(mean(pos_error_2R(idx).^2)));

%% ---------------- (Optional) Sanity Plots ----------------
% figure; plot(t, theta1_log, t, theta2_log); title('Joint Angles'); grid on;
% figure; plot(t, omega1_log, t, omega2_log); title('Joint Velocities'); grid on;

%% ---------------- PID Controller Function ----------------
function [theta, omega, x_act, y_act] = pid_2dof(theta_ref1, theta_ref2, L1, L2, dt, J, B, Kp, Ki, Kd, Kt)
    N = length(theta_ref1);
    theta1 = zeros(1, N);
    omega1 = zeros(1, N);
    theta2 = zeros(1, N);
    omega2 = zeros(1, N);
    err1_int = 0; err2_int = 0;
    err1_prev = 0; err2_prev = 0;
    x_act = zeros(1, N);
    y_act = zeros(1, N);

    % initialize first sample (avoid initial NaN errors)
    x_act(1) = L1*cos(theta1(1)) + L2*cos(theta1(1)+theta2(1));
    y_act(1) = L1*sin(theta1(1)) + L2*sin(theta1(1)+theta2(1));

    for k = 2:N
        % Joint 1 (PID position loop + motor dynamics)
        e1 = theta_ref1(k) - theta1(k-1);
        err1_int = err1_int + e1*dt;
        dedt1 = (e1 - err1_prev)/dt;
        T1 = Kt*(Kp*e1 + Ki*err1_int + Kd*dedt1);
        domega1 = (T1 - B*omega1(k-1))/J;
        omega1(k) = omega1(k-1) + domega1*dt;
        theta1(k) = theta1(k-1) + omega1(k)*dt;
        err1_prev = e1;

        if ~isempty(theta_ref2)
            % Joint 2 (PID position loop + motor dynamics)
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

    theta = theta1;
    omega = omega1;
end
