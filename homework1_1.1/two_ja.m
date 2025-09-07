%% ------------------- 1R vs 2R SCARA Jacobi Comparison -------------------
clear; clc; close all;

%% ---------------- Common Parameters ----------------
L1 = 1;          % Link length 1 (m)
L2 = 0.8;        % Link length 2 (m)
dt = 0.001;      % Time step (s)
t = 0:dt:5;      % Time vector (0 to 5 seconds)

%% ---------------- Reference Trajectories ----------------
% 1R Single Joint
theta_ref_1R = 0.5*sin(0.5*t);  % Reference joint angle
x_ref_1R = L1*cos(theta_ref_1R); % Reference X position
y_ref_1R = L1*sin(theta_ref_1R); % Reference Y position

% 2R Planar SCARA
x_ref_2R = 1 + 0.5*cos(0.5*t);  % Reference X trajectory (circular path)
y_ref_2R = 0.5 + 0.5*sin(0.5*t);% Reference Y trajectory (circular path)

%% ---------------- 1R PID Simulation ----------------
% System parameters
J = 0.01;        % Moment of inertia (kg·m²)
B = 0.001;       % Damping coefficient
Kt = 0.05;       % Torque constant

% PID gains
Kp = 80;         % Proportional gain
Ki = 30;         % Integral gain
Kd = 2;          % Derivative gain

% Run PID simulation for 1DOF system
[theta_1R, omega_1R, x_act_1R, y_act_1R] = pid_2dof(theta_ref_1R, [], L1, 0, dt, J, B, Kp, Ki, Kd, Kt);

%% ---------------- 2R SCARA Jacobi Control ----------------
% Initial joint angles
theta1 = 0;      
theta2 = 0;

% Initialize arrays for actual positions
x_act_2R = zeros(size(t)); 
y_act_2R = zeros(size(t));
Kp_end = 20;     % End effector position gain

% Simulation loop
for k = 2:length(t)
    % Current end effector position (forward kinematics)
    x = L1*cos(theta1) + L2*cos(theta1+theta2);
    y = L1*sin(theta1) + L2*sin(theta1+theta2);
    
    % Position error
    ex = x_ref_2R(k) - x;
    ey = y_ref_2R(k) - y;
    e_vec = [ex; ey];
    
    % Jacobian matrix
    J_mat = [-L1*sin(theta1)-L2*sin(theta1+theta2), -L2*sin(theta1+theta2);
              L1*cos(theta1)+L2*cos(theta1+theta2),  L2*cos(theta1+theta2)];
    
    % Calculate joint angle increments using pseudoinverse to avoid singularities
    dtheta = pinv(J_mat) * (Kp_end*e_vec);
    
    % Update joint angles
    theta1 = theta1 + dtheta(1)*dt;
    theta2 = theta2 + dtheta(2)*dt;
    
    % Save current end effector position
    x_act_2R(k) = L1*cos(theta1) + L2*cos(theta1+theta2);
    y_act_2R(k) = L1*sin(theta1) + L2*sin(theta1+theta2);
end

%% ---------------- Position Errors Calculation ----------------
pos_error_1R = sqrt((x_act_1R - x_ref_1R).^2 + (y_act_1R - y_ref_1R).^2);
pos_error_2R = sqrt((x_act_2R - x_ref_2R).^2 + (y_act_2R - y_ref_2R).^2);

%% ---------------- Plot Comparison ----------------
figure;
plot(t, pos_error_1R, 'r','LineWidth',1.5); hold on;
plot(t, pos_error_2R, 'b','LineWidth',1.5);
xlabel('Time (s)'); 
ylabel('Position Error (m)');
title('1R vs 2R SCARA Position Error Comparison (Jacobian Inverse Control)');
legend('1R Single Joint','2R Planar SCARA');
grid on;

%% ---------------- Error Metrics ----------------
fprintf('Max Error 1R: %.4f m\n', max(pos_error_1R));
fprintf('Max Error 2R: %.4f m\n', max(pos_error_2R));
fprintf('RMS Error 1R: %.4f m\n', sqrt(mean(pos_error_1R.^2)));
fprintf('RMS Error 2R: %.4f m\n', sqrt(mean(pos_error_2R.^2)));

%% ---------------- PID Controller Function ----------------
function [theta, omega, x_act, y_act] = pid_2dof(theta_ref1, theta_ref2, L1, L2, dt, J, B, Kp, Ki, Kd, Kt)
    N = length(theta_ref1);
    % Initialize arrays
    theta1 = zeros(1, N); 
    omega1 = zeros(1, N);
    theta2 = zeros(1, N); 
    omega2 = zeros(1, N);
    err1_int = 0;  % Integral error for joint 1
    err2_int = 0;  % Integral error for joint 2
    err1_prev = 0; % Previous error for joint 1
    err2_prev = 0; % Previous error for joint 2
    x_act = zeros(1, N); 
    y_act = zeros(1, N);

    for k = 2:N
        % Control for joint 1
        e1 = theta_ref1(k) - theta1(k-1);
        err1_int = err1_int + e1*dt;
        dedt1 = (e1 - err1_prev)/dt;
        T1 = Kt*(Kp*e1 + Ki*err1_int + Kd*dedt1);
        domega1 = (T1 - B*omega1(k-1))/J;
        omega1(k) = omega1(k-1) + domega1*dt;
        theta1(k) = theta1(k-1) + omega1(k)*dt;
        err1_prev = e1;

        if ~isempty(theta_ref2)
            % Control for joint 2 (if used)
            e2 = theta_ref2(k) - theta2(k-1);
            err2_int = err2_int + e2*dt;
            dedt2 = (e2 - err2_prev)/dt;
            T2 = Kt*(Kp*e2 + Ki*err2_int + Kd*dedt2);
            domega2 = (T2 - B*omega2(k-1))/J;
            omega2(k) = omega2(k-1) + domega2*dt;
            theta2(k) = theta2(k-1) + omega2(k)*dt;
            err2_prev = e2;

            % Forward kinematics for 2R
            x_act(k) = L1*cos(theta1(k)) + L2*cos(theta1(k)+theta2(k));
            y_act(k) = L1*sin(theta1(k)) + L2*sin(theta1(k)+theta2(k));
        else
            % Forward kinematics for 1R
            x_act(k) = L1*cos(theta1(k));
            y_act(k) = L1*sin(theta1(k));
        end
    end

    % Assign outputs
    theta = theta1;
    omega = omega1;
end
