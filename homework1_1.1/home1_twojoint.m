clear; clc; close all;

%% Robot definition (rigidBodyTree, 2R SCARA planar)
L1 = 1; L2 = 0.8; % link lengths
robot = rigidBodyTree('DataFormat','struct','MaxNumBodies',3);

% Link 1
body1 = rigidBody('link1');
jnt1 = rigidBodyJoint('joint1','revolute');
setFixedTransform(jnt1,trvec2tform([0 0 0]));
jnt1.JointAxis = [0 0 1];  % rotation about z-axis
body1.Joint = jnt1;
addBody(robot,body1,'base');

% Link 2
body2 = rigidBody('link2');
jnt2 = rigidBodyJoint('joint2','revolute');
setFixedTransform(jnt2,trvec2tform([L1 0 0])); % offset by L1 along x
jnt2.JointAxis = [0 0 1];
body2.Joint = jnt2;
addBody(robot,body2,'link1');

%% Reference end-effector trajectory (circle)
dt = 0.05; 
t = 0:dt:10;
x_ref = 1 + 0.5*cos(0.5*t);
y_ref = 0.5 + 0.5*sin(0.5*t);

%% Inverse Kinematics with continuity
theta1_ref = zeros(size(t));
theta2_ref = zeros(size(t));

for k = 1:length(t)
    % compute cos(theta2)
    c2 = (x_ref(k)^2 + y_ref(k)^2 - L1^2 - L2^2) / (2*L1*L2);
    c2 = max(min(c2,1),-1);  % clamp to [-1,1]
    % two possible solutions for theta2
    s2_pos = sqrt(1-c2^2);
    s2_neg = -sqrt(1-c2^2);
    th2_1 = atan2(s2_pos,c2);
    th2_2 = atan2(s2_neg,c2);
    % corresponding theta1
    th1_1 = atan2(y_ref(k),x_ref(k)) - atan2(L2*s2_pos,L1+L2*c2);
    th1_2 = atan2(y_ref(k),x_ref(k)) - atan2(L2*s2_neg,L1+L2*c2);

    if k==1
        % initial solution (choose elbow-down by default)
        theta1_ref(k) = th1_1;
        theta2_ref(k) = th2_1;
    else
        % choose solution closer to previous (continuity)
        if norm([th1_1-theta1_ref(k-1), th2_1-theta2_ref(k-1)]) < ...
           norm([th1_2-theta1_ref(k-1), th2_2-theta2_ref(k-1)])
            theta1_ref(k) = th1_1; theta2_ref(k) = th2_1;
        else
            theta1_ref(k) = th1_2; theta2_ref(k) = th2_2;
        end
    end
end

%% Animation using rigidBodyTree
figure;
ax = show(robot); % initial draw
ax.XLim = [-2 2]; ax.YLim = [-2 2]; ax.ZLim = [-1 1];
hold on;
plot(x_ref,y_ref,'r--','LineWidth',1.5); % reference circle
title('SCARA End-Effector Tracking (rigidBodyTree)');

for k = 1:length(t)
    config = homeConfiguration(robot); % struct array
    config(1).JointPosition = theta1_ref(k);
    config(2).JointPosition = theta2_ref(k);
    show(robot,config,'PreservePlot',false,'FastUpdate',true);
    plot(x_ref(k),y_ref(k),'g*'); % actual EE position
    drawnow;
end

%% Error analysis
x_actual = L1*cos(theta1_ref)+L2*cos(theta1_ref+theta2_ref);
y_actual = L1*sin(theta1_ref)+L2*sin(theta1_ref+theta2_ref);
pos_error = sqrt((x_actual-x_ref).^2 + (y_actual-y_ref).^2);

figure;
plot(t,pos_error,'k','LineWidth',1.5);
xlabel('Time (s)'); ylabel('Position Error (m)');
title('End-Effector Tracking Error with Continuous IK');
grid on;





