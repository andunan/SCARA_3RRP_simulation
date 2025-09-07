clear; clc; close all;

%% Common parameters
L1 = 1; L2 = 0.8;
J = 0.01; B = 0.001; Kt = 0.05;
Kp = 80; Ki = 30; Kd = 2;
dt = 0.001; t = 0:dt:5;

%% ---------------- 1R Single Joint ----------------
theta_ref = 0.5*sin(0.5*t);
x_ref_1R = L1*cos(theta_ref);
y_ref_1R = L1*sin(theta_ref);

theta = zeros(size(t)); omega = zeros(size(t));
err_int = 0; err_prev = 0;
x_act = zeros(size(t)); y_act = zeros(size(t));

for k = 2:length(t)
    e = theta_ref(k) - theta(k-1);
    err_int = err_int + e*dt; dedt = (e-err_prev)/dt;
    i = Kp*e + Ki*err_int + Kd*dedt; T = Kt*i;
    domega = (T - B*omega(k-1))/J;
    omega(k) = omega(k-1) + domega*dt;
    theta(k) = theta(k-1) + omega(k)*dt;
    err_prev = e;
    x_act(k) = L1*cos(theta(k));
    y_act(k) = L1*sin(theta(k));
end
pos_error_1R = sqrt((x_act-x_ref_1R).^2 + (y_act-y_ref_1R).^2);

%% ---------------- 2R Planar SCARA ----------------
x_ref = 1 + 0.5*cos(0.5*t);
y_ref = 0.5 + 0.5*sin(0.5*t);

theta1_ref = zeros(size(t)); theta2_ref = zeros(size(t));
for k = 1:length(t)
    c2 = (x_ref(k)^2+y_ref(k)^2-L1^2-L2^2)/(2*L1*L2);
    c2 = max(min(c2,1),-1);
    s2 = sqrt(1-c2^2);
    th2_1 = atan2(s2,c2); th2_2 = atan2(-s2,c2);
    th1_1 = atan2(y_ref(k),x_ref(k))-atan2(L2*s2,L1+L2*c2);
    th1_2 = atan2(y_ref(k),x_ref(k))-atan2(-L2*s2,L1+L2*c2);
    if k==1, theta1_ref(k)=th1_1; theta2_ref(k)=th2_1;
    else
        if norm([th1_1-theta1_ref(k-1), th2_1-theta2_ref(k-1)]) < ...
           norm([th1_2-theta1_ref(k-1), th2_2-theta2_ref(k-1)])
            theta1_ref(k)=th1_1; theta2_ref(k)=th2_1;
        else, theta1_ref(k)=th1_2; theta2_ref(k)=th2_2; end
    end
end

theta1=zeros(size(t)); omega1=zeros(size(t));
theta2=zeros(size(t)); omega2=zeros(size(t));
err1_int=0; err2_int=0; err1_prev=0; err2_prev=0;
x_act=zeros(size(t)); y_act=zeros(size(t));

for k=2:length(t)
    e1=theta1_ref(k)-theta1(k-1);
    err1_int=err1_int+e1*dt; dedt1=(e1-err1_prev)/dt;
    i1=Kp*e1+Ki*err1_int+Kd*dedt1; T1=Kt*i1;
    domega1=(T1-B*omega1(k-1))/J;
    omega1(k)=omega1(k-1)+domega1*dt;
    theta1(k)=theta1(k-1)+omega1(k)*dt; err1_prev=e1;

    e2=theta2_ref(k)-theta2(k-1);
    err2_int=err2_int+e2*dt; dedt2=(e2-err2_prev)/dt;
    i2=Kp*e2+Ki*err2_int+Kd*dedt2; T2=Kt*i2;
    domega2=(T2-B*omega2(k-1))/J;
    omega2(k)=omega2(k-1)+domega2*dt;
    theta2(k)=theta2(k-1)+omega2(k)*dt; err2_prev=e2;

    x_act(k)=L1*cos(theta1(k))+L2*cos(theta1(k)+theta2(k));
    y_act(k)=L1*sin(theta1(k))+L2*sin(theta1(k)+theta2(k));
end
pos_error_2R = sqrt((x_act-x_ref).^2+(y_act-y_ref).^2);

%% ---------------- 3-DOF SCARA (R-R-P) ----------------
z_ref = 0.2*sin(0.5*t);

theta1_ref = zeros(size(t)); theta2_ref = zeros(size(t));
for k = 1:length(t)
    c2=(x_ref(k)^2+y_ref(k)^2-L1^2-L2^2)/(2*L1*L2);
    c2=max(min(c2,1),-1);
    s2=sqrt(1-c2^2);
    th2_1=atan2(s2,c2); th2_2=atan2(-s2,c2);
    th1_1=atan2(y_ref(k),x_ref(k))-atan2(L2*s2,L1+L2*c2);
    th1_2=atan2(y_ref(k),x_ref(k))-atan2(-L2*s2,L1+L2*c2);
    if k==1, theta1_ref(k)=th1_1; theta2_ref(k)=th2_1;
    else
        if norm([th1_1-theta1_ref(k-1), th2_1-theta2_ref(k-1)]) < ...
           norm([th1_2-theta1_ref(k-1), th2_2-theta2_ref(k-1)])
            theta1_ref(k)=th1_1; theta2_ref(k)=th2_1;
        else, theta1_ref(k)=th1_2; theta2_ref(k)=th2_2; end
    end
end

theta1=zeros(size(t)); omega1=zeros(size(t));
theta2=zeros(size(t)); omega2=zeros(size(t));
z=zeros(size(t)); vz=zeros(size(t));
err1_int=0; err2_int=0; errz_int=0;
err1_prev=0; err2_prev=0; errz_prev=0;
x_act=zeros(size(t)); y_act=zeros(size(t)); z_act=zeros(size(t));

for k=2:length(t)
    % Joint 1
    e1=theta1_ref(k)-theta1(k-1);
    err1_int=err1_int+e1*dt; dedt1=(e1-err1_prev)/dt;
    i1=Kp*e1+Ki*err1_int+Kd*dedt1; T1=Kt*i1;
    domega1=(T1-B*omega1(k-1))/J;
    omega1(k)=omega1(k-1)+domega1*dt;
    theta1(k)=theta1(k-1)+omega1(k)*dt; err1_prev=e1;

    % Joint 2
    e2=theta2_ref(k)-theta2(k-1);
    err2_int=err2_int+e2*dt; dedt2=(e2-err2_prev)/dt;
    i2=Kp*e2+Ki*err2_int+Kd*dedt2; T2=Kt*i2;
    domega2=(T2-B*omega2(k-1))/J;
    omega2(k)=omega2(k-1)+domega2*dt;
    theta2(k)=theta2(k-1)+omega2(k)*dt; err2_prev=e2;

    % Joint 3 (prismatic)
    ez=z_ref(k)-z(k-1);
    errz_int=errz_int+ez*dt; dedtz=(ez-errz_prev)/dt;
    i3=Kp*ez+Ki*errz_int+Kd*dedtz; Fz=Kt*i3;
    dvz=(Fz-B*vz(k-1))/J;
    vz(k)=vz(k-1)+dvz*dt;
    z(k)=z(k-1)+vz(k)*dt; errz_prev=ez;

    x_act(k)=L1*cos(theta1(k))+L2*cos(theta1(k)+theta2(k));
    y_act(k)=L1*sin(theta1(k))+L2*sin(theta1(k)+theta2(k));
    z_act(k)=z(k);
end
pos_error_RRP = sqrt((x_act-x_ref).^2+(y_act-y_ref).^2+(z_act-z_ref).^2);

%% ---------------- Error comparison plot ----------------
figure;
plot(t,pos_error_1R,'r','LineWidth',1.5); hold on;
plot(t,pos_error_2R,'b','LineWidth',1.5);
plot(t,pos_error_RRP,'g','LineWidth',1.5);
xlabel('Time (s)'); ylabel('Position Error (m)');
title('End-Effector Tracking Error Comparison');
legend('1R Single Joint','2R Planar SCARA','3-DOF SCARA (R-R-P)');
grid on;
