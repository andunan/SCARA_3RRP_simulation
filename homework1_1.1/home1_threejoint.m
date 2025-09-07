clear; clc; close all;

%% Robot definition (rigidBodyTree, SCARA: R-R-P)
L1 = 1; L2 = 0.8; % link lengths
robot = rigidBodyTree('DataFormat','struct','MaxNumBodies',4);

% Joint 1: revolute
body1 = rigidBody('link1');
jnt1 = rigidBodyJoint('joint1','revolute');
setFixedTransform(jnt1,trvec2tform([0 0 0]));
jnt1.JointAxis = [0 0 1];
body1.Joint = jnt1;
addBody(robot,body1,'base');

% Joint 2: revolute
body2 = rigidBody('link2');
jnt2 = rigidBodyJoint('joint2','revolute');
setFixedTransform(jnt2,trvec2tform([L1 0 0]));
jnt2.JointAxis = [0 0 1];
body2.Joint = jnt2;
addBody(robot,body2,'link1');

% Joint 3: prismatic (Z up-down)
body3 = rigidBody('link3');
jnt3 = rigidBodyJoint('joint3','prismatic');
setFixedTransform(jnt3,trvec2tform([L2 0 0]));
jnt3.JointAxis = [0 0 1];
body3.Joint = jnt3;
addBody(robot,body3,'link2');

%% Motor parameters
J = 0.01; B = 0.001; Kt = 0.05;  % assume same for all joints
Kp = 80; Ki = 30; Kd = 2;        % PID gains

% Time
dt = 0.001; 
t = 0:dt:10;

%% Reference trajectory
x_ref = 1 + 0.5*cos(0.5*t);
y_ref = 0.5 + 0.5*sin(0.5*t);
z_ref = 0.2*sin(0.5*t);  % vertical oscillation

%% Inverse Kinematics for R-R
theta1_ref = zeros(size(t));
theta2_ref = zeros(size(t));

for k = 1:length(t)
    c2 = (x_ref(k)^2 + y_ref(k)^2 - L1^2 - L2^2)/(2*L1*L2);
    c2 = max(min(c2,1),-1);
    s2 = sqrt(1-c2^2);
    th2_1 = atan2(s2,c2);
    th2_2 = atan2(-s2,c2);
    th1_1 = atan2(y_ref(k),x_ref(k)) - atan2(L2*s2,L1+L2*c2);
    th1_2 = atan2(y_ref(k),x_ref(k)) - atan2(-L2*s2,L1+L2*c2);

    if k==1
        theta1_ref(k) = th1_1; theta2_ref(k) = th2_1;
    else
        if norm([th1_1-theta1_ref(k-1), th2_1-theta2_ref(k-1)]) < ...
           norm([th1_2-theta1_ref(k-1), th2_2-theta2_ref(k-1)])
            theta1_ref(k) = th1_1; theta2_ref(k) = th2_1;
        else
            theta1_ref(k) = th1_2; theta2_ref(k) = th2_2;
        end
    end
end

%% Initialize states
theta1 = zeros(size(t)); omega1 = zeros(size(t));
theta2 = zeros(size(t)); omega2 = zeros(size(t));
z = zeros(size(t)); vz = zeros(size(t));

err1_int = 0; err2_int = 0; errz_int = 0;
err1_prev = 0; err2_prev = 0; errz_prev = 0;

x_actual = zeros(size(t));
y_actual = zeros(size(t));
z_actual = zeros(size(t));

%% Simulation Loop
for k = 2:length(t)
    % Joint 1 (revolute)
    e1 = theta1_ref(k) - theta1(k-1);
    err1_int = err1_int + e1*dt;
    dedt1 = (e1 - err1_prev)/dt;
    i1 = Kp*e1 + Ki*err1_int + Kd*dedt1;
    T1 = Kt*i1;
    domega1 = (T1 - B*omega1(k-1))/J;
    omega1(k) = omega1(k-1) + domega1*dt;
    theta1(k) = theta1(k-1) + omega1(k)*dt;
    err1_prev = e1;

    % Joint 2 (revolute)
    e2 = theta2_ref(k) - theta2(k-1);
    err2_int = err2_int + e2*dt;
    dedt2 = (e2 - err2_prev)/dt;
    i2 = Kp*e2 + Ki*err2_int + Kd*dedt2;
    T2 = Kt*i2;
    domega2 = (T2 - B*omega2(k-1))/J;
    omega2(k) = omega2(k-1) + domega2*dt;
    theta2(k) = theta2(k-1) + omega2(k)*dt;
    err2_prev = e2;

    % Joint 3 (prismatic, vertical)
    ez = z_ref(k) - z(k-1);
    errz_int = errz_int + ez*dt;
    dedtz = (ez - errz_prev)/dt;
    i3 = Kp*ez + Ki*errz_int + Kd*dedtz;
    Fz = Kt*i3;  % motor force
    dvz = (Fz - B*vz(k-1))/J;
    vz(k) = vz(k-1) + dvz*dt;
    z(k) = z(k-1) + vz(k)*dt;
    errz_prev = ez;

    % Forward kinematics
    x_actual(k) = L1*cos(theta1(k)) + L2*cos(theta1(k)+theta2(k));
    y_actual(k) = L1*sin(theta1(k)) + L2*sin(theta1(k)+theta2(k));
    z_actual(k) = z(k);
end

%% Animation
figure;
ax = show(robot,homeConfiguration(robot));
ax.XLim = [-2 2]; ax.YLim = [-2 2]; ax.ZLim = [-1 1];
hold on;
plot3(x_ref,y_ref,z_ref,'r--','LineWidth',1.5);
title('SCARA (R-R-P) End-Effector Tracking with PID Control');

for k = 1:50:length(t)
    config = homeConfiguration(robot);
    config(1).JointPosition = theta1(k);
    config(2).JointPosition = theta2(k);
    config(3).JointPosition = z(k);
    show(robot,config,'PreservePlot',false,'FastUpdate',true);
    plot3(x_actual(k),y_actual(k),z_actual(k),'g*');
    drawnow;
end

%% Error analysis
pos_error = sqrt((x_actual-x_ref).^2 + (y_actual-y_ref).^2 + (z_actual-z_ref).^2);

figure;
plot(t,pos_error,'k','LineWidth',1.5);
xlabel('Time (s)'); ylabel('Position Error (m)');
title('End-Effector Tracking Error (SCARA R-R-P)');
grid on;
