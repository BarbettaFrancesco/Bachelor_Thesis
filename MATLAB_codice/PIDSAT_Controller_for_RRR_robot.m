clc
clear
close all
% Time---------------------------------------------------------------------
tf=10;
N=1000*tf;
Nt=tf/N;
t=0:tf/N:tf;
% DoF----------------------------------------------------------------------
n=3;
% Parameters---------------------------------------------------------------
L1=0.5; % link lengths [m]  
L2=0.5;
L3=0.4;

dc1=L1/2; % link CoMs (on local x axis) [m]
dc2=L2/2; 
dc3=L3/2; 

m1=15; % link masses [kg]
m2=10;
m3=5;

r1=0.2;  % links as full cylinders with uniform mass of radius r [m] 
I1zz=(1/2)*m1*r1^2; % [kg*m^2]
r2=0.1;
I2xx=(1/2)*m2*r2^2;
I2yy=(1/12)*m2*(3*r2^2+L2^2);
I2zz=I2yy;
r3=0.1;
I3xx=(1/2)*m3*r3^2;
I3yy=(1/12)*m3*(3*r3^2+L3^2);
I3zz=I3yy;

g0=9.81; % acceleration of gravity [m/s^2]

a1=I1zz+I2xx+I3xx; % from a1 to a6 [kg*m^2]
a2=I2yy+m2*dc2^2+m3*L2^2-I2xx;
a3=I3yy+m3*dc3^2-I3xx;
a4=m3*L2*dc3;
a5=I2yy+m2*dc2^2+m3*dc3^2+I3yy+m3*L2^2;
a6=I3yy+m3*dc3^2;
a7=(m2*dc2+m3*L2)*g0;  % a7 and a8 [kg*m^2/s^2]
a8=m3*dc3*g0;
q_int=[0;0;0];
% Current and Desried Joint Angles & Velocities-------------------------------------------------------
%Current Parameters
xin1 = pi/2;
xin2 = 0;
xin3 = pi/4;
xin4=0;
xin5=0;
xin6=0;

%Desired Parameters
xdes1=pi/3;
xdes2=pi/2;
xdes3=pi/6;  
xdes4=0;
xdes5=0;
xdes6=0;
x_0=[xin1;xin2;xin3;xin4;xin5;xin6];
x_des=[xdes1;xdes2;xdes3;xdes4;xdes5;xdes6];

% Create RRR Robot for 3D simulation with Robotics Toolbox-----------------
%Link([THETA D A ALPHA SIGMA]) SIGMA=0 for revolute joint, SIGMA=1 for....
%prismatic joint
startup_rvc
L(1)= Link([0 0.5 0 pi/2 0]);
L(2)= Link([0 0 0.5 0 0]);
L(3)= Link([0 0 0.4 0 0]);
RRR_Rob = SerialLink(L);
RRR_Rob.name='Robot 3R';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Solution-----------------------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:1:length(t)
    Time=t(i)
    x(:,1)=x_0;
    % States---------------------------------------------------------------
    q1=x(1,i);
    q2=x(2,i);
    q3=x(3,i);
    dq1=x(4,i);
    dq2=x(5,i);
    dq3=x(6,i);
    q=[q1;q2;q3];
    dq=[dq1;dq2;dq3];
    % Dynamics-------------------------------------------------------------
      M = [a1 + a4*cos(q3) + a4*cos(2*q2 + q3) + a3*cos(q2 + q3)^2 + a2*cos(q2)^2,                 0,               0;...
         0, a5 + 2*a4*cos(q3), a6 + a4*cos(q3);...
         0,   a6 + a4*cos(q3),              a6];
    C =[ - dq2*(a4*sin(2*q2 + q3) + a3*cos(q2 + q3)*sin(q2 + q3) + a2*cos(q2)*sin(q2)) - dq3*((a4*sin(q3))/2 + (a4*sin(2*q2 + q3))/2 + a3*cos(q2 + q3)*sin(q2 + q3)), -dq1*(a4*sin(2*q2 + q3) + a3*cos(q2 + q3)*sin(q2 + q3) + a2*cos(q2)*sin(q2)), -dq1*((a4*sin(q3))/2 + (a4*sin(2*q2 + q3))/2 + a3*cos(q2 + q3)*sin(q2 + q3));.....
                                                                               dq1*(a4*sin(2*q2 + q3) + a3*cos(q2 + q3)*sin(q2 + q3) + a2*cos(q2)*sin(q2)),                                                              -a4*dq3*sin(q3),                                            - a4*dq2*sin(q3) - a4*dq3*sin(q3);.....
                                                                                dq1*((a4*sin(q3))/2 + (a4*sin(2*q2 + q3))/2 + a3*cos(q2 + q3)*sin(q2 + q3)),                                                               a4*dq2*sin(q3),                                                                            0];
    g =[0;.....
        g0*m3*(dc3*cos(q2 + q3) + L2*cos(q2)) + dc2*g0*m2*cos(q2);.....
                                    dc3*g0*m3*cos(q2 + q3)];
    Df=diag([0.1,0.1,0.1]);
    % Input----------------------------------------------------------------
    Kp=180*eye(3);
    Kd=100*eye(3);
    Ki=50*eye(3);

    q_int=q_int+(x_des(1:3)-q)*Nt;
    q_int = saturate_integral_tanh(q_int);
    u(:,i)=Kp*(x_des(1:3)-q)+Kd*(x_des(4:6)-dq)+Ki*q_int;
    % System---------------------------------------------------------------
    f=[dq;inv(M)*(u(:,i)-C*dq-Df*dq-g)];
    x(:,i+1)=x(:,i)+f*Nt;
    % Error----------------------------------------------------------------
    error_q1(i)=x_des(1)-q(1,1);
    error_q2(i)=x_des(2)-q(2,1);
    error_q3(i)=x_des(3)-q(3,1);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plots--------------------------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%--------------------------- 3D Simulation --------------------------------
figure(1)
for a=1:100:length(t)
  RRR_Rob.plot([x(1,a) x(2,a) x(3,a)])
  pause(0.0001)
end
hold off
% Plot della norma dell'errore
% Calcola la norma dell'errore a ogni istante di tempo
error_norm = sqrt(error_q1.^2 + error_q2.^2 + error_q3.^2);

% Creare una nuova figura
figure;

% Prima sottotrama (grafico della norma dell'errore) - posizionato in alto
subplot(2, 1, 1); % 2 righe, 1 colonna, 1° grafico
hold on; grid on; box on;
plot(t, error_norm, 'b', 'LineWidth', 1.5);
xlabel('Time [s]');
ylabel('Norm of Position Error [rad]');
title('Norm of Joint Errors Over Time');

% Seconda sottotrama (grafico dei torques) - posizionato in basso
subplot(2, 1, 2); % 2 righe, 1 colonna, 2° grafico
hold on; grid on; box on;
plot(t, u(1,1:length(t)), 'r', 'LineWidth', 1.5); % Torque 1 - rosso
plot(t, u(2,1:length(t)), 'g', 'LineWidth', 1.5); % Torque 2 - verde
plot(t, u(3,1:length(t)), 'b', 'LineWidth', 1.5); % Torque 3 - blu

xlabel('Time [s]');
ylabel('Torque [Nm]');
title('Control Torques Over Time');
legend('Torque 1', 'Torque 2', 'Torque 3'); % Legenda per i torques

% Assicurarsi che entrambi i grafici siano visibili correttamente
hold off;


function q_int_sat = saturate_integral_sin(q_int)

    q_int_sat = q_int;

    for j = 1:length(q_int)
        if q_int(j) > pi/2
            q_int_sat(j) = 1;
        elseif q_int(j) < -pi/2
            q_int_sat(j) = -1;
        else
            q_int_sat(j) = sin(q_int(j));
        end
    end
end

function q_int_sat = saturate_integral_tanh(q_int)

    q_int_sat = q_int;

    for j = 1:length(q_int)
        q_int_sat(j) = tanh(q_int(j));
      
        end
    end
