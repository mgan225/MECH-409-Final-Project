function fitJointAngles
% Matlab function to perform a simple polynomial fit to the joint angles
% estimated from surface marker data using an OpenSim inverse kinematics
% analysis.

close all
degree = 5;

% Read in joint angle curves from OpenSim inverse kinematics results.
% Note that time is in units of sec and joint angles are in units of deg.
% Relevant data is stored in the following columns:
% Data               Column
% time               1
% hip_flexion_r      8
% hip_adduction_r    9
% hip_rotation_r     10
% knee_angle_r       11
% ankle_angle_r      12
% subtalar_angle_r   13
% hip_flexion_l      15
% hip_adduction_l    16
% hip_rotation_l     17
% knee_angle_l       18
% ankle_angle_l      19
% subtalar_angle_l   20
data = xlsread('power_kick1_angles.xlsx');

% Truncate data to the time window when the plant leg is flat on
% the ground and the kicking leg is performing the kicking motion.
data([1:120 202:end],:) = []; % 0.6 to 1.0 sec

time = data(:,1);
dataCols = [8:13 15:20];
data = data(:,dataCols);

% Fit each joint angle using a polynomial of specified degree.
npts = size(data,1);

A = [ones(npts,degree+1)];

for i = 0:degree
    A(:,i+1) = time.^i;
end

for i = 1:12
    b = data(:,i);
    x = A\b;
    coefs(:,i) = x;
    dataFit(:,i) = A*x;
end

% Output quintic polynomial coefficients as
% y = a0+a1*t+a2*t^2+a3*t^3+a4*t^4+a5*t^5 where
% coefs(:,i) = [a0 a1 a2 a3 a4 a5]'
csvwrite('power_kick1_coefs.csv',coefs);

% Plot the relevant joint angles to verify that the correct columns
% were selected
tstart = 0.6;
tend = 1.0;
subplot(3,2,1), plot(time,data(:,1),'b-','LineWidth',2)
hold on
plot(time,data(:,2),'r-','LineWidth',2)
plot(time,data(:,3),'g-','LineWidth',2)
plot(time,dataFit(:,1),'b--','LineWidth',2)
plot(time,dataFit(:,2),'r--','LineWidth',2)
plot(time,dataFit(:,3),'g--','LineWidth',2)
axis([tstart tend -40 100])
xlabel('time (sec)')
ylabel('right hip angles (deg)')

subplot(3,2,2), plot(time,data(:,7),'b-','LineWidth',2)
hold on
plot(time,data(:,8),'r-','LineWidth',2)
plot(time,data(:,9),'g-','LineWidth',2)
plot(time,dataFit(:,7),'b--','LineWidth',2)
plot(time,dataFit(:,8),'r--','LineWidth',2)
plot(time,dataFit(:,9),'g--','LineWidth',2)
axis([tstart tend -40 100])
xlabel('time (sec)')
ylabel('leg hip angles (deg)')
legend('flexion','adduction','rotation')

subplot(3,2,3), plot(time,data(:,4),'b-','LineWidth',2)
hold on
plot(time,dataFit(:,4),'b--','LineWidth',2)
axis([tstart tend -120 20])
xlabel('time (sec)')
ylabel('right knee angle (deg)')

subplot(3,2,4), plot(time,data(:,10),'b-','LineWidth',2)
hold on
plot(time,dataFit(:,10),'b--','LineWidth',2)
axis([tstart tend -120 20])
xlabel('time (sec)')
ylabel('left knee angle (deg)')
legend('flexion')

subplot(3,2,5), plot(time,data(:,5),'b-','LineWidth',2)
hold on
plot(time,data(:,6),'r-','LineWidth',2)
plot(time,dataFit(:,5),'b--','LineWidth',2)
plot(time,dataFit(:,6),'r--','LineWidth',2)
axis([tstart tend -80 60])
xlabel('time (sec)')
ylabel('right ankle angles (deg)')

subplot(3,2,6), plot(time,data(:,11),'b-','LineWidth',2)
hold on
plot(time,data(:,12),'r-','LineWidth',2)
plot(time,dataFit(:,11),'b--','LineWidth',2)
plot(time,dataFit(:,12),'r--','LineWidth',2)
axis([tstart tend -80 60])
xlabel('time (sec)')
ylabel('left ankle angles (deg)')
legend('flexion','inversion')
