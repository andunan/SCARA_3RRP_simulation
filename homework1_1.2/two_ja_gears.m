%% SCARA 2R Robot - Direct Drive vs 10:1 Gear in Simulink
clear; clc; close all;

%% ---------------- Common Parameters ----------------
L1 = 1;          % Link length 1 (m)
L2 = 0.8;        % Link length 2 (m)
dt = 0.001;      % Time step (s)
t = 0:dt:5;      % Time vector (0 to 5 seconds)

%% ---------------- Reference Trajectories ----------------
% 1R Single Joint
theta_ref_1R = 0.5*sin(0.5*t);   % Reference joint angle
x_ref_1R = L1*cos(theta_ref_1R); % Reference X position
y_ref_1R = L1*sin(theta_ref_1R); % Reference Y position

% 2R Planar SCARA
x_ref_2R = 1 + 0.5*cos(0.5*t);   % Reference X trajectory (circular path)
y_ref_2R = 0.5 + 0.5*sin(0.5*t); % Reference Y trajectory (circular path)

% --- reference velocity (task space) for feedforward ---
dx_ref_2R = [diff(x_ref_2R)/dt, 0];
dy_ref_2R = [diff(y_ref_2R)/dt, 0];

%% ---------------- 1R PID Simulation ----------------
% Motor parameters
J = 0.01;        % Moment of inertia (kg·m²)
B = 0.001;       % Damping coefficient
Kt = 0.05;       % Torque constant

% PID gains (position loop in joint space)
Kp = 80;         % Proportional gain
Ki = 30;         % Integral gain
Kd = 2;          % Derivative gain

% Run PID simulation for 1DOF system (returns actual XY for 1R)
[theta_1R, omega_1R, x_act_1R, y_act_1R] = pid_2dof(theta_ref_1R, [], L1, 0, dt, J, B, Kp, Ki, Kd, Kt);

%% ---------------- 2R SCARA Jacobian + Velocity Loop + Motor Dynamics ----------------
% Common control parameters (shared by both systems for fair comparison)
Kp_end   = 12;  Ki_end = 4;   E_INT_LIM = 0.6;  LEAK = 0.1;
lambda   = 0.12;
Kp_v     = 8;   Ki_v   = 0;   Kd_v      = 0;
OMEGA_DES_LIM = 8; TAU_LIM = 4;

% Baseline motor parameters 
Jm_base = 0.01;   Bm_base = 0.001;   Kt_base = 0.05;

% Gear ratio
G = 10;  % motor:joint = 10:1

% —— Direct Drive
[x2R_DD, y2R_DD, tau1_DD, tau2_DD, omg1_DD, omg2_DD, th1_DD, th2_DD] = sim_2R_jacob_dyn( ...
    L1, L2, dt, t, x_ref_2R, y_ref_2R, dx_ref_2R, dy_ref_2R, ...
    Jm_base, Bm_base, Kt_base, ...
    Kp_end, Ki_end, E_INT_LIM, LEAK, lambda, ...
    Kp_v, Ki_v, Kd_v, OMEGA_DES_LIM, TAU_LIM);

% —— Geared (10:1) — Equivalent to motor shaft
Jm_ge = (G^2)*Jm_base;   Bm_ge = (G^2)*Bm_base;   Kt_ge = Kt_base/G;
[x2R_GE, y2R_GE, tau1_GE, tau2_GE, omg1_GE, omg2_GE, th1_GE, th2_GE] = sim_2R_jacob_dyn( ...
    L1, L2, dt, t, x_ref_2R, y_ref_2R, dx_ref_2R, dy_ref_2R, ...
    Jm_ge, Bm_ge, Kt_ge, ...
    Kp_end, Ki_end, E_INT_LIM, LEAK, lambda, ...
    Kp_v, Ki_v, Kd_v, OMEGA_DES_LIM, TAU_LIM);

% To match existing variable names used later (pos_error_2R):
x_act_2R    = x2R_DD;   y_act_2R    = y2R_DD;    % 2R Direct Drive
x_act_2R_GE = x2R_GE;   y_act_2R_GE = y2R_GE;    % 2R Geared


%% ---------------- Position Errors Calculation ----------------
% 1R (Direct Drive)
pos_error_1R_DD = sqrt((x_act_1R - x_ref_1R).^2 + (y_act_1R - y_ref_1R).^2);

% 1R (Geared: run pid_2dof again with same parameters)
G = 10;  J_GE = (G^2)*J;  B_GE = (G^2)*B;  Kt_GE = Kt/G;
[~, ~, x1R_GE, y1R_GE] = pid_2dof(theta_ref_1R, [], L1, 0, dt, J_GE, B_GE, Kp, Ki, Kd, Kt_GE);
pos_error_1R_GE = sqrt((x1R_GE - x_ref_1R).^2 + (y1R_GE - y_ref_1R).^2);

% 2R (Direct Drive & Geared)
pos_error_2R_DD = sqrt((x_act_2R    - x_ref_2R).^2 + (y_act_2R    - y_ref_2R).^2);
pos_error_2R_GE = sqrt((x_act_2R_GE - x_ref_2R).^2 + (y_act_2R_GE - y_ref_2R).^2);

% Skip the first sample to avoid initialization bias
idx = 2:length(t);

%% ---------------- Figure 1: 1R vs 2R (Direct-Drive only) ----------------
figure;
plot(t, pos_error_1R_DD, 'r','LineWidth',1.5); hold on;
plot(t, pos_error_2R_DD, 'b','LineWidth',1.5);
xlabel('Time (s)'); ylabel('Position Error (m)');
title('Direct-Drive Only — 1R (PID Dyn.) vs 2R (Jacobian+Vel. Loop+Dyn.)');
legend('1R Direct-Drive','2R Direct-Drive','Location','northeast');
grid on;

%% ---------------- Figure 2: Geared vs Direct-Drive (G = 10:1) ----------------
figure;
tiledlayout(2,1);

% 2A: 1R comparison (Direct Drive vs Geared)
nexttile;
plot(t, pos_error_1R_DD, 'r','LineWidth',1.5); hold on;
plot(t, pos_error_1R_GE, 'k','LineWidth',1.5);
ylabel('Position Error (m)');
title('1R: Direct-Drive vs Geared (G = 10:1)');
legend('1R Direct-Drive','1R Geared','Location','northeast'); grid on;

% 2B: 2R comparison (Direct Drive vs Geared)
nexttile;
plot(t, pos_error_2R_DD, 'b','LineWidth',1.5); hold on;
plot(t, pos_error_2R_GE, 'm','LineWidth',1.5);
xlabel('Time (s)'); ylabel('Position Error (m)');
title('2R: Direct-Drive vs Geared (G = 10:1)');
legend('2R Direct-Drive','2R Geared','Location','northeast'); grid on;

%% ---------------- Metrics Table (Max/RMS/Settling/Rise/PeakTau/PeakOmega/Energy) ----------------
% Notes:
% - SettlingTime: earliest time entering and staying within eps (error stays <= eps)
% - RiseTime: first time entering eps (no requirement to stay)
% - EnergyProxy: \int sum_j |tau_j * omega_j| dt ; for 1R only j=1

eps_band = 1e-3 * 5;    % 5 mm tolerance
idx = 2:length(t);      % skip the first sample

% ----- 1R Direct Drive & Geared: rerun 1R with logging to obtain tau/omega -----
G = 10;  J_GE = (G^2)*J;  B_GE = (G^2)*B;  Kt_GE = Kt/G;
[~, ~, x1R_GE, y1R_GE] = pid_2dof(theta_ref_1R, [], L1, 0, dt, J_GE, B_GE, Kp, Ki, Kd, Kt_GE);

% Helper: 1R with logging (same model as pid_2dof)
[~, tau1R_DD, omg1R_DD] = run_1R_with_logs(theta_ref_1R, L1, dt, J,   B,   Kp, Ki, Kd, Kt);
[~, tau1R_GE, omg1R_GE] = run_1R_with_logs(theta_ref_1R, L1, dt, J_GE, B_GE, Kp, Ki, Kd, Kt_GE);

% Error sequences 
pos_error_1R_DD = sqrt((x_act_1R - x_ref_1R).^2 + (y_act_1R - y_ref_1R).^2);
pos_error_1R_GE = sqrt((x1R_GE   - x_ref_1R).^2 + (y1R_GE   - y_ref_1R).^2);
pos_error_2R_DD = sqrt((x2R_DD   - x_ref_2R).^2 + (y2R_DD   - y_ref_2R).^2);
pos_error_2R_GE = sqrt((x2R_GE   - x_ref_2R).^2 + (y2R_GE   - y_ref_2R).^2);

% Energy proxy (integral of |tau*omega|)
energy_1R_DD = trapz(t(idx), abs(tau1R_DD(idx).*omg1R_DD(idx)));
energy_1R_GE = trapz(t(idx), abs(tau1R_GE(idx).*omg1R_GE(idx)));
energy_2R_DD = trapz(t(idx), abs(tau1_DD(idx).*omg1_DD(idx)) + abs(tau2_DD(idx).*omg2_DD(idx)));
energy_2R_GE = trapz(t(idx), abs(tau1_GE(idx).*omg1_GE(idx)) + abs(tau2_GE(idx).*omg2_GE(idx)));

% Peak torque / velocity
peakTau_1R_DD = max(abs(tau1R_DD(idx)));
peakTau_1R_GE = max(abs(tau1R_GE(idx)));
peakTau_2R_DD = max(max(abs(tau1_DD(idx))), max(abs(tau2_DD(idx))));
peakTau_2R_GE = max(max(abs(tau1_GE(idx))), max(abs(tau2_GE(idx))));

peakOmg_1R_DD = max(abs(omg1R_DD(idx)));
peakOmg_1R_GE = max(abs(omg1R_GE(idx)));
peakOmg_2R_DD = max(max(abs(omg1_DD(idx))), max(abs(omg2_DD(idx))));
peakOmg_2R_GE = max(max(abs(omg1_GE(idx))), max(abs(omg2_GE(idx))));

% Rise/Settling (first time entering eps & time to stay within eps)
rise1 = first_enter_time(t, pos_error_1R_DD, eps_band);
sett1 = settle_time(t, pos_error_1R_DD, eps_band);
rise1g = first_enter_time(t, pos_error_1R_GE, eps_band);
sett1g = settle_time(t, pos_error_1R_GE, eps_band);

rise2 = first_enter_time(t, pos_error_2R_DD, eps_band);
sett2 = settle_time(t, pos_error_2R_DD, eps_band);
rise2g = first_enter_time(t, pos_error_2R_GE, eps_band);
sett2g = settle_time(t, pos_error_2R_GE, eps_band);

% RMS/Max
rms1  = sqrt(mean(pos_error_1R_DD(idx).^2));  max1  = max(pos_error_1R_DD(idx));
rms1g = sqrt(mean(pos_error_1R_GE(idx).^2));  max1g = max(pos_error_1R_GE(idx));
rms2  = sqrt(mean(pos_error_2R_DD(idx).^2));  max2  = max(pos_error_2R_DD(idx));
rms2g = sqrt(mean(pos_error_2R_GE(idx).^2));  max2g = max(pos_error_2R_GE(idx));

% Create table
Which   = ["1R Direct-Drive"; "1R Geared 10:1"; "2R Direct-Drive"; "2R Geared 10:1"];
MaxErr  = [max1; max1g; max2; max2g];
RMSErr  = [rms1; rms1g; rms2; rms2g];
RiseT   = [rise1; rise1g; rise2; rise2g];
SettT   = [sett1; sett1g; sett2; sett2g];
PeakTau = [peakTau_1R_DD; peakTau_1R_GE; peakTau_2R_DD; peakTau_2R_GE];
PeakOmg = [peakOmg_1R_DD; peakOmg_1R_GE; peakOmg_2R_DD; peakOmg_2R_GE];
Energy  = [energy_1R_DD; energy_1R_GE; energy_2R_DD; energy_2R_GE];

metricsTbl = table(Which, MaxErr, RMSErr, RiseT, SettT, PeakTau, PeakOmg, Energy)

% Also print a compact version
fprintf('\n=== Metrics (eps = %.1f mm) ===\n', eps_band*1e3);
for i=1:height(metricsTbl)
    fprintf('%-16s  Max=%.4f  RMS=%.4f  Rise=%.3fs  Sett=%.3fs  Tau_pk=%.3f  Omg_pk=%.3f  Energy=%.4f\n', ...
        metricsTbl.Which{i}, metricsTbl.MaxErr(i), metricsTbl.RMSErr(i), ...
        metricsTbl.RiseT(i), metricsTbl.SettT(i), metricsTbl.PeakTau(i), ...
        metricsTbl.PeakOmg(i), metricsTbl.Energy(i));
end

%% ---------------- Extra Metrics: Torque Ripple, AvgPower, EnergyPerMeter ----------------
% Define a simple "ripple" metric: RMS after removing low-frequency trend, and peak-to-peak
% Low-frequency trend approximated by moving average (~50 ms window, adjustable)
win = max(3, round(0.05/dt));   % 50ms 

% 1R: torque time series (already obtained in run_1R_with_logs)
tau1R_DD_detr = tau1R_DD - movmean(tau1R_DD, win);
tau1R_GE_detr = tau1R_GE - movmean(tau1R_GE, win);
rippleRMS_1R_DD = rms(tau1R_DD_detr(idx));
rippleRMS_1R_GE = rms(tau1R_GE_detr(idx));
ripplePP_1R_DD  = max(tau1R_DD(idx)) - min(tau1R_DD(idx));
ripplePP_1R_GE  = max(tau1R_GE(idx)) - min(tau1R_GE(idx));

% 2R: use L2 norm to synthesize "total torque sequence", then calculate ripple
% (can also report per joint)
tauMag_DD = hypot(tau1_DD, tau2_DD);
tauMag_GE = hypot(tau1_GE, tau2_GE);
tauMag_DD_detr = tauMag_DD - movmean(tauMag_DD, win);
tauMag_GE_detr = tauMag_GE - movmean(tauMag_GE, win);
rippleRMS_2R_DD = rms(tauMag_DD_detr(idx));
rippleRMS_2R_GE = rms(tauMag_GE_detr(idx));
ripplePP_2R_DD  = max(tauMag_DD(idx)) - min(tauMag_DD(idx));
ripplePP_2R_GE  = max(tauMag_GE(idx)) - min(tauMag_GE(idx));

% Average power (proxy): mean(|tau * omega|) (sum over both joints for 2R)
avgPwr_1R_DD = mean(abs(tau1R_DD(idx).*omg1R_DD(idx)));
avgPwr_1R_GE = mean(abs(tau1R_GE(idx).*omg1R_GE(idx)));
avgPwr_2R_DD = mean(abs(tau1_DD(idx).*omg1_DD(idx)) + abs(tau2_DD(idx).*omg2_DD(idx)));
avgPwr_2R_GE = mean(abs(tau1_GE(idx).*omg1_GE(idx)) + abs(tau2_GE(idx).*omg2_GE(idx)));

% Path length (2R: approximate reference circle length; 1R: actual end-effector trajectory length)
pathLen_2R = trapz(t(idx), sqrt( (dx_ref_2R(idx)).^2 + (dy_ref_2R(idx)).^2 ));
vx_1R = [diff(x_act_1R)/dt, 0]; vy_1R = [diff(y_act_1R)/dt, 0];
pathLen_1R = trapz(t(idx), sqrt(vx_1R(idx).^2 + vy_1R(idx).^2));

% Energy per meter (approx. J/m)
Epm_1R_DD = energy_1R_DD / max(pathLen_1R, eps);
Epm_1R_GE = energy_1R_GE / max(pathLen_1R, eps);
Epm_2R_DD = energy_2R_DD / max(pathLen_2R, eps);
Epm_2R_GE = energy_2R_GE / max(pathLen_2R, eps);

% Extend table
TorqueRippleRMS = [rippleRMS_1R_DD; rippleRMS_1R_GE; rippleRMS_2R_DD; rippleRMS_2R_GE];
TorqueRipplePP  = [ripplePP_1R_DD;  ripplePP_1R_GE;  ripplePP_2R_DD;  ripplePP_2R_GE ];
AvgPower        = [avgPwr_1R_DD;    avgPwr_1R_GE;    avgPwr_2R_DD;    avgPwr_2R_GE   ];
EnergyPerMeter  = [Epm_1R_DD;       Epm_1R_GE;       Epm_2R_DD;       Epm_2R_GE      ];

metricsTbl = addvars(metricsTbl, TorqueRippleRMS, TorqueRipplePP, AvgPower, EnergyPerMeter, ...
    'After','Energy');

% Optionally: print key columns
fprintf('\n=== Extra Metrics ===\n');
for i=1:height(metricsTbl)
    fprintf('%-16s  RippleRMS=%.4f  RipplePP=%.4f  AvgPwr=%.4f  E_per_m=%.4f\n', ...
        metricsTbl.Which{i}, metricsTbl.TorqueRippleRMS(i), metricsTbl.TorqueRipplePP(i), ...
        metricsTbl.AvgPower(i), metricsTbl.EnergyPerMeter(i));
end

%% ---------------- Error Metrics (printed) ----------------
fprintf('--- 1R (PID) ---\n');
fprintf('Direct-Drive:  Max = %.4f m, RMS = %.4f m\n', max(pos_error_1R_DD(idx)), sqrt(mean(pos_error_1R_DD(idx).^2)));
fprintf('Geared 10:1:   Max = %.4f m, RMS = %.4f m\n', max(pos_error_1R_GE(idx)), sqrt(mean(pos_error_1R_GE(idx).^2)));

fprintf('--- 2R (Jacobian) ---\n');
fprintf('Direct-Drive:  Max = %.4f m, RMS = %.4f m\n', max(pos_error_2R_DD(idx)), sqrt(mean(pos_error_2R_DD(idx).^2)));
fprintf('Geared 10:1:   Max = %.4f m, RMS = %.4f m\n', max(pos_error_2R_GE(idx)), sqrt(mean(pos_error_2R_GE(idx).^2)));

%% ----------------- save for animation -------------------

save('traj_for_animation.mat', 't','dt','L1','L2', ...
     'th1_DD','th2_DD','th1_GE','th2_GE', ...
     'x_ref_2R','y_ref_2R');


%% ---------------- (Optional) Sanity Plots ----------------
% figure; plot(t, theta1_log, t, theta2_log); title('Joint Angles'); grid on;
% figure; plot(t, omega1_log, t, omega2_log); title('Joint Velocities'); grid on;

%% ---------------- Function: sim_2R_jacob_dyn (Jacobian + Vel. Loop + Motor Dynamics) ----------------
function [x_act_2R, y_act_2R, tau1_log, tau2_log, omega1_log, omega2_log, theta1_log, theta2_log] = sim_2R_jacob_dyn( ...
        L1, L2, dt, t, x_ref, y_ref, dx_ref, dy_ref, ...
        Jm, Bm, Kt, ...
        Kp_end, Ki_end, E_INT_LIM, LEAK, lambda, ...
        Kp_v, Ki_v, Kd_v, OMEGA_DES_LIM, TAU_LIM)


    tau1_log = zeros(size(t));
    tau2_log = zeros(size(t));
    omega1_log = zeros(size(t));
    omega2_log = zeros(size(t));
    omega1_log(1) = 0; omega2_log(1) = 0;   % 初值


    % —— Use IK at the first reference point as initial values
    x0 = x_ref(1);  y0 = y_ref(1);
    c2 = (x0^2 + y0^2 - L1^2 - L2^2)/(2*L1*L2); c2 = max(min(c2,1),-1);
    s2 = sqrt(1 - c2^2);
    th2 = atan2(s2, c2);
    th1 = atan2(y0, x0) - atan2(L2*s2, L1 + L2*c2);

    theta1 = th1; theta2 = th2;
    omega1 = 0;   omega2 = 0;

    theta1_log = zeros(size(t));
    theta2_log = zeros(size(t));
    theta1_log(1) = th1;   % Initial values
    theta2_log(1) = th2;


    e1_v_prev = 0; e2_v_prev = 0;
    e1_v_int  = 0; e2_v_int  = 0;
    e_int = [0;0];

    x_act_2R = zeros(size(t));
    y_act_2R = zeros(size(t));
    x_act_2R(1) = L1*cos(theta1) + L2*cos(theta1 + theta2);
    y_act_2R(1) = L1*sin(theta1) + L2*sin(theta1 + theta2);

    for k = 2:length(t)
        % Current end-effector
        x = L1*cos(theta1) + L2*cos(theta1 + theta2);
        y = L1*sin(theta1) + L2*sin(theta1 + theta2);
        e_vec = [x_ref(k)-x; y_ref(k)-y];

        % Task space: leaky integration + reference velocity feedforward
        e_int = (1 - LEAK*dt)*e_int + e_vec*dt;
        e_int = max(min(e_int, E_INT_LIM), -E_INT_LIM);
        v_ref = [dx_ref(k); dy_ref(k)];
        v_task = v_ref + Kp_end*e_vec + Ki_end*e_int;

        % Damped pseudo-inverse
        J_mat = [-L1*sin(theta1) - L2*sin(theta1 + theta2), -L2*sin(theta1 + theta2);
                  L1*cos(theta1) + L2*cos(theta1 + theta2),  L2*cos(theta1 + theta2)];
        JtJ = J_mat.' * J_mat;
        J_pinv_damped = (JtJ + (lambda^2)*eye(2)) \ (J_mat.');
        omega_des = J_pinv_damped * v_task;
        omega_des = max(min(omega_des, OMEGA_DES_LIM), -OMEGA_DES_LIM);

        % Velocity loop → torque
        e1_v = omega_des(1) - omega1;
        e2_v = omega_des(2) - omega2;
        e1_v_int = e1_v_int + e1_v*dt;
        e2_v_int = e2_v_int + e2_v*dt;
        tau1 = Kt * (Kp_v*e1_v + Ki_v*e1_v_int + Kd_v*(e1_v - e1_v_prev)/dt);
        tau2 = Kt * (Kp_v*e2_v + Ki_v*e2_v_int + Kd_v*(e2_v - e2_v_prev)/dt);
        tau1 = max(min(tau1, TAU_LIM), -TAU_LIM);
        tau2 = max(min(tau2, TAU_LIM), -TAU_LIM);
        tau1_log(k) = tau1;   
        tau2_log(k) = tau2; 

        % Motor dynamics
        alpha1 = (tau1 - Bm*omega1)/Jm;
        alpha2 = (tau2 - Bm*omega2)/Jm;

        omega1 = omega1 + alpha1*dt;   theta1 = theta1 + omega1*dt;
        omega2 = omega2 + alpha2*dt;   theta2 = theta2 + omega2*dt;
        omega1_log(k) = omega1;    
        omega2_log(k) = omega2;    
        theta1_log(k) = theta1;
        theta2_log(k) = theta2;



        e1_v_prev = e1_v; e2_v_prev = e2_v;

        x_act_2R(k) = L1*cos(theta1) + L2*cos(theta1 + theta2);
        y_act_2R(k) = L1*sin(theta1) + L2*sin(theta1 + theta2);
    end
end


%% ---------------- PID Controller Function (modified) ----------------
function [theta, omega, x_act, y_act, tau_log, i_log] = pid_2dof( ...
        theta_ref1, theta_ref2, L1, L2, dt, J, B, Kp, Ki, Kd, Kt)

    N = length(theta_ref1);
    theta1 = zeros(1,N); omega1 = zeros(1,N);
    theta2 = zeros(1,N); omega2 = zeros(1,N);
    err1_int = 0; err2_int = 0; err1_prev = 0; err2_prev = 0;
    x_act = zeros(1,N); y_act = zeros(1,N);
    tau_log = zeros(2,N); i_log = zeros(2,N);

    % Physical limits (adjust as needed)
    I_LIM   = 10;     % Current limit [A]
    TAU_LIM = 4;       % Torque limit [N·m]
    % Anti-windup back-calculation coefficient (simple back-calculation)
    AWB = 0.2;

    % Initialize first sample
    x_act(1) = L1*cos(theta1(1)) + L2*cos(theta1(1)+theta2(1));
    y_act(1) = L1*sin(theta1(1)) + L2*sin(theta1(1)+theta2(1));

    for k = 2:N
        % ---- Joint 1 ----
        e1 = theta_ref1(k) - theta1(k-1);
        dedt1 = (e1 - err1_prev)/dt;
        u1 = Kp*e1 + Ki*err1_int + Kd*dedt1;      % Controller output (approx. current command)
        i1 = max(min(u1, I_LIM), -I_LIM);         % Current limit
        tau1 = Kt * i1;                           % Torque
        % anti-windup: back-calculate saturation error
        err1_int = err1_int + (e1 + AWB*(i1 - u1))*dt;

        domega1 = (tau1 - B*omega1(k-1))/J;
        omega1(k) = omega1(k-1) + domega1*dt;
        theta1(k) = theta1(k-1) + omega1(k)*dt;
        err1_prev = e1;

        % ---- Joint 2 (if exists) ----
        if ~isempty(theta_ref2)
            e2 = theta_ref2(k) - theta2(k-1);
            dedt2 = (e2 - err2_prev)/dt;
            u2 = Kp*e2 + Ki*err2_int + Kd*dedt2;
            i2 = max(min(u2, I_LIM), -I_LIM);
            tau2 = Kt * i2;
            err2_int = err2_int + (e2 + AWB*(i2 - u2))*dt;

            domega2 = (tau2 - B*omega2(k-1))/J;
            omega2(k) = omega2(k-1) + domega2*dt;
            theta2(k) = theta2(k-1) + omega2(k)*dt;
            err2_prev = e2;

            x_act(k) = L1*cos(theta1(k)) + L2*cos(theta1(k)+theta2(k));
            y_act(k) = L1*sin(theta1(k)) + L2*sin(theta1(k)+theta2(k));

            tau_log(:,k) = [tau1; tau2]; i_log(:,k) = [i1; i2];
        else
            x_act(k) = L1*cos(theta1(k)); y_act(k) = L1*sin(theta1(k));
            tau_log(:,k) = [tau1; 0];     i_log(:,k) = [i1; 0];
        end
    end

    theta = theta1; omega = omega1;   % Keep legacy interface for 1R
end

%% ------------------- 1R PID dynamics with logs ------------------
function [theta1, tau_log, omega_log] = run_1R_with_logs(theta_ref, L1, dt, J, B, Kp, Ki, Kd, Kt)
    N = length(theta_ref);
    theta1 = zeros(1,N); omega_log = zeros(1,N); tau_log = zeros(1,N);
    e_int = 0; e_prev = 0;
    for k=2:N
        e = theta_ref(k) - theta1(k-1);
        e_int = e_int + e*dt;
        de = (e - e_prev)/dt;
        tau = Kt*(Kp*e + Ki*e_int + Kd*de);
        domega = (tau - B*omega_log(k-1))/J;
        omega_log(k) = omega_log(k-1) + domega*dt;
        theta1(k) = theta1(k-1) + omega_log(k)*dt;
        tau_log(k) = tau;
        e_prev = e;
    end
end

%% ----------------- Rise/Settling time calculation --------------------
function rt = first_enter_time(t, err, eps_band)
    k = find(abs(err) <= eps_band, 1, 'first');
    if isempty(k), rt = NaN; else, rt = t(k); end
end

function st = settle_time(t, err, eps_band)
    st = NaN;
    for k = 1:length(t)
        if all(abs(err(k:end)) <= eps_band)
            st = t(k); break;
        end
    end
end

