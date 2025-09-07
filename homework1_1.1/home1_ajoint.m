clear; clc; close all;

%% Robot definition (rigidBodyTree, 1R planar arm)
L1 = 1; % link length
robot = rigidBodyTree('DataFormat','struct','MaxNumBodies',2);

% Link 1
body1 = rigidBody('link1');
jnt1 = rigidBodyJoint('joint1','revolute');
setFixedTransform(jnt1,trvec2tform([0 0 0]));
jnt1.JointAxis = [0 0 1]; % planar rotation
body1.Joint = jnt1;
addBody(robot,body1,'base');

%% Motor parameters (for single joint)
J = 0.01; B = 0.001; Kt = 0.05;

% PID controller gains
Kp = 80; Ki = 30; Kd = 2;

% Time setup
dt = 0.001; 
t = 0:dt:10;

%% Reference trajectory (arc in XY plane)
theta_ref = 0.5*sin(0.5*t); % desired joint trajectory
x_ref = L1*cos(theta_ref);
y_ref = L1*sin(theta_ref);

%% Initialize states
theta = zeros(size(t));
omega = zeros(size(t));
error_int = 0; error_prev = 0;

x_actual = zeros(size(t));
y_actual = zeros(size(t));

%% Simulation Loop
for k = 2:length(t)
    % PID control
    e = theta_ref(k) - theta(k-1);
    error_int = error_int + e*dt;
    dedt = (e - error_prev)/dt;
    i = Kp*e + Ki*error_int + Kd*dedt;
    Tm = Kt*i;

    % Motor dynamics
    domega = (Tm - B*omega(k-1)) / J;
    omega(k) = omega(k-1) + domega*dt;
    theta(k) = theta(k-1) + omega(k)*dt;
    error_prev = e;

    % Forward kinematics
    x_actual(k) = L1*cos(theta(k));
    y_actual(k) = L1*sin(theta(k));
end

%% Animation
figure;
ax = show(robot,homeConfiguration(robot));
ax.XLim = [-1.5 1.5]; ax.YLim = [-1.5 1.5]; ax.ZLim = [-1 1];
hold on;
plot(x_ref,y_ref,'r--','LineWidth',1.5); % reference trajectory
title('Single-Joint SCARA Arm Tracking (rigidBodyTree)');

for k = 1:50:length(t)
    config = homeConfiguration(robot);
    config(1).JointPosition = theta(k);
    show(robot,config,'PreservePlot',false,'FastUpdate',true);
    plot(x_actual(k),y_actual(k),'g*'); % actual EE position
    drawnow;
end

%% Error analysis
pos_error = sqrt((x_actual-x_ref).^2 + (y_actual-y_ref).^2);

figure;
plot(t,pos_error,'k','LineWidth',1.5);
xlabel('Time (s)'); ylabel('Position Error (m)');
title('End-Effector Tracking Error (Single Joint)');
grid on;

