%% SCARA 2R Robot - Direct Drive vs 10:1 Gear in Simulink
clear; clc; close all;

%% ---------------- Build 2R SCARA rigidBodyTree (with end-effector 'tool') ----------------
L1 = 1; L2 = 0.8;
robot = rigidBodyTree('DataFormat','struct','MaxNumBodies',4);

% Link 1
body1 = rigidBody('link1');
jnt1  = rigidBodyJoint('joint1','revolute');
setFixedTransform(jnt1, trvec2tform([0 0 0]));
jnt1.JointAxis = [0 0 1];
body1.Joint = jnt1;
addBody(robot, body1, 'base');

% Link 2 (joint2 is at the end of link1: offset L1 along x)
body2 = rigidBody('link2');
jnt2  = rigidBodyJoint('joint2','revolute');
setFixedTransform(jnt2, trvec2tform([L1 0 0]));
jnt2.JointAxis = [0 0 1];
body2.Joint = jnt2;
addBody(robot, body2, 'link1');

% >>> Add an end-effector 'tool' at the tip of link2 (offset L2 along x)
tool = rigidBody('tool');
fixJ = rigidBodyJoint('fix','fixed');
setFixedTransform(fixJ, trvec2tform([L2 0 0]));
tool.Joint = fixJ;
addBody(robot, tool, 'link2');


%% ---------------- Load controlled trajectories (from two_ja.m) ----------------
S = load('traj_for_animation.mat');    % contains th1_DD, th2_DD, th1_GE, th2_GE, t, x_ref_2R, y_ref_2R
t = S.t; th1_DD = S.th1_DD; th2_DD = S.th2_DD;
th1_GE = S.th1_GE; th2_GE = S.th2_GE;
x_ref  = S.x_ref_2R; y_ref  = S.y_ref_2R;

%% Choose which to animate: 'DD' or 'GE'
whichRun = 'DD';   % Change to 'GE' to play the geared version

switch whichRun
    case 'DD',  th1 = th1_DD; th2 = th2_DD; tag = 'Direct-Drive';
    case 'GE',  th1 = th1_GE; th2 = th2_GE; tag = 'Geared 10:1';
end

%% ---------------- Figure & Video setup ----------------
fig = figure('Color','w','Position',[100 100 800 600]);
ax = axes('Parent',fig);
show(robot, homeConfiguration(robot), 'Parent', ax); hold(ax,'on');
axis(ax,'equal'); grid(ax,'on');
ax.XLim = [-2 2]; ax.YLim = [-2 2]; ax.ZLim = [-1 1];
title(ax, ['SCARA Animation (',tag,') — Controlled Actual Motion']);
plot(ax, x_ref, y_ref, 'r--','LineWidth',1.2);    % reference path

% Video writer (optional)
makeVideo = true;
if makeVideo
    v = VideoWriter(['scara_',lower(whichRun),'.mp4'],'MPEG-4');
    v.FrameRate = 30; open(v);
end

%% ---------------- Animate ----------------
cfg = homeConfiguration(robot);
n = numel(t);
skip = max(1, round(1/(v.FrameRate*(t(2)-t(1)))));   % Frame skipping according to video frame rate

for k = 1:skip:n
    cfg(1).JointPosition = th1(k);
    cfg(2).JointPosition = th2(k);
    show(robot, cfg, 'PreservePlot', false, 'FastUpdate', true, 'Parent', ax);
    % Draw the current end-effector point
    xe = L1*cos(th1(k)) + L2*cos(th1(k)+th2(k));
    ye = L1*sin(th1(k)) + L2*sin(th1(k)+th2(k));
    plot(ax, xe, ye, 'g.','MarkerSize',12);

    drawnow limitrate;
    if makeVideo
        writeVideo(v, getframe(fig));
    end
end

if makeVideo, close(v); end

%% ---------------- Error analysis (actual vs reference) ----------------
% Compute actual end-effector positions from animated trajectory
x_actual = L1*cos(th1) + L2*cos(th1 + th2);
y_actual = L1*sin(th1) + L2*sin(th1 + th2);

% Reference trajectory
x_ref = S.x_ref_2R;
y_ref = S.y_ref_2R;

% Position error
pos_error = sqrt((x_actual - x_ref).^2 + (y_actual - y_ref).^2);

% Plot error curve
figure;
plot(t, pos_error, 'k', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Position Error (m)');
title(['End-Effector Tracking Error — ', tag]);
grid on;
