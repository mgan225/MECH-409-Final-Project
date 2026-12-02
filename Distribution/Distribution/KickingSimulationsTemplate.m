function KickingSimulationsTemplate
%===========================================================================
% File: KickingModelOut.m created May 16 2021 by MotionGenesis 5.9.
% Portions copyright (c) 2009-2020 Motion Genesis LLC. are licensed under
% the 3-clause BSD license.  https://opensource.org/licenses/BSD-3-Clause.
% This copyright notice must appear in all copies and distributions.
% MotionGenesis Professional Licensee: fregly.
%===========================================================================

close all % Close all plot windows

% Define global variables to make changing number of points fast and easy
global npts degree Tfit Tcoefs pp check
degree = 5;
% Tfit = 'spline';
Tfit = 'poly';
check = 0;

% Unit conversions
DEGtoRAD = pi/180.0;
RADtoDEG = 180.0/pi;

% For numerical integration, note that we will need to convert the one set
% of second order ODEs into two sets of first order ODEs using state-space
% notation:
% x = [q1; q2; q3; q4; q1Dt; q2Dt; q3Dt; q4Dt]
% so that
% xp = [q1Dt; q2Dt; q3Dt; q4Dt; q1DDt; q2DDt; q3DDt; q4DDt]
% where x is the state and xp is the state derivative

%--------------------------------------------------------------------------
% First perform an inverse dynamic simulation where the time histories of
% q1 through q4 and their first two time derivatives are input and the
% three hip torques and one knee torque on the right leg are output.
fprintf('Performing inverse dynamic simulation . . .\n')

% Load and fit kicking joint angle data in degrees (must convert to
% radians before fitting with a polynomial).
% The joint angle fitting code is taken from fitJointAngles.m.
data = xlsread('power_kick1_angles.xlsx');
data([1:120 202:end],:) = []; % Truncate data to 0.6 to 1.0 sec
t = data(:,1);
dataCols = [8:11]; % The 4 time-varying right leg joint angles
data = data(:,dataCols)*DEGtoRAD; % First four columns are q1 through q4
npts = size(data,1);

% Calculate time histories of q1, q1Dt, q1DDt through q4, q4Dt, q4DDt at the
% specified time points using up to a 5th degree polynomial.
% The logic for this section comes from the Matlab program fitJointAngles.m.
% q = a0+a1*t+a2*t^2+a3*t^3+a4*t^4+a5*t^5
% qDt = a1+2*a2*t+3*a3*t^2+4*a4*t^3+5*a5*t^4
% qDDt = 2*a2+6*a3*t+12*a4*t^2+20*a5*t^3
A = zeros(npts,degree+1);
ADt = zeros(npts,degree);
ADDt = zeros(npts,degree-1);

for i = 0:degree
    A(:,i+1) = t.^i;
end

for i = 0:degree-1
    ADt(:,i+1) = (i+1)*t.^i;
end


for i = 0:degree-2
    ADDt(:,i+1) = (i+1)*(i+2)*t.^i;
end

q = zeros(npts,4);
qDt = zeros(npts,4);
qDDt = zeros(npts,4);

for i = 1:4
    b = data(:,i);
    qcoefs = PolyFit(t,b,degree);

    y = qcoefs(1:end,1);
    q(:,i) = A*y;
    
    yDt = qcoefs(2:end,1);
    qDt(:,i) = ADt*yDt;
    
    yDDt = qcoefs(3:end,1);
    qDDt(:,i) = ADDt*yDDt;
end

subplot(2,2,1), plot(t,data(:,1),'k-',t,q(:,1),'r--')
xlabel('time (sec)')
ylabel('q1 (rad)')
legend('Exp','Fit')
subplot(2,2,2), plot(t,data(:,2),'k-',t,q(:,2),'r--')
xlabel('time (sec)')
ylabel('q2 (rad)')
subplot(2,2,3), plot(t,data(:,3),'k-',t,q(:,3),'r--')
xlabel('time (sec)')
ylabel('q3 (rad)')
subplot(2,2,4), plot(t,data(:,4),'k-',t,q(:,4),'r--')
xlabel('time (sec)')
ylabel('q4 (rad)')

% Save state and state derivative matrices.
% Rows are time points, columns are q, qp, and qpp values
xinv = [q qDt];
xinvDt = [qDt qDDt];

% Perform an inverse dynamic simulation to calculate the time histories
% of TKRz, THRy, THRx, and THRz
Tinv = zeros(npts,4);

for i = 1:npts
    t0 = t(i,1);
    x0 = xinv(i,:)';
    xDt0 = xinvDt(i,:)';
    
    Tinv0 = InverseDynamics(t0,x0,xDt0);
    
    Tinv(i,:) = Tinv0';
end

fprintf('Completed inverse dynamic simulation . . .\n')

%--------------------------------------------------------------------------
% Next perform a forward dynamic simulation where q1, q2, q3, and q4 are
% solved in a forward dynamic sense assuming initial conditions and applied
% joint torques are known.
fprintf('Performing forward dynamic simulation . . .\n')

% Specify initial state vector
x0 = xinv(1,:)';

% Fit joint torques from inverse dynamics to use as controls
Tfwd = zeros(npts,4);

switch Tfit
    % Using cubic interpolating spline
    case 'spline'
        for i = 1:4
            pp{i} = spline(t,Tinv(:,i));
            Tfwd(:,i) = ppval(pp{i},t);
        end    
    
    % Using polynomial of specified degree
    % Double the degree to fit the torques more closely
    case 'poly'
        degree = 2*degree; 
        Tcoefs = zeros(degree+1,4);

        for i = 1:4
            b = Tinv(:,i);
            Tcoefs(:,i) = PolyFit(t,b,degree);
        end

        A = zeros(npts,degree+1);

        for i = 0:degree
            A(:,i+1) = t.^i;
        end

        for i = 1:4
            y = Tcoefs(:,i);
            Tfwd(:,i) = A*y;
        end  
end

figure
subplot(2,2,1), plot(t,Tinv(:,1),'k-',t,Tfwd(:,1),'r--')
xlabel('time (sec)')
ylabel('TKRz (Nm)')
legend('Inv','Fit')
subplot(2,2,2), plot(t,Tinv(:,2),'k-',t,Tfwd(:,2),'r--')
xlabel('time (sec)')
ylabel('THRy (Nm)')
subplot(2,2,3), plot(t,Tinv(:,3),'k-',t,Tfwd(:,3),'r--')
xlabel('time (sec)')
ylabel('THRx (Nm)')
subplot(2,2,4), plot(t,Tinv(:,4),'k-',t,Tfwd(:,4),'r--')
xlabel('time (sec)')
ylabel('THRz (Nm)')

% Perform numerical integration using Matlab's ODE45 integrator
% Note that the solution gives us x.
% Note that I tightened up 'RelTol,' the relative tolerance on each
% integration step, from 1e-3 to 1e-5 to get the total mechanical
% energy check to work (see below).
tspan = t';
options = odeset('AbsTol',1e-8,'RelTol',1e-7);
[t,xfwd] = ode45(@ForwardDynamics,tspan,x0,options);

fprintf('Completed forward dynamic simulation . . .\n')

%--------------------------------------------------------------------------
% Plot results from the two simulations - inverse and forward.
% Inverse curves will be plotted in black and forward curves in red.
% Plot q1 q2 q3 q4 in the first row and TKRz THRy THRx THRz in the second
% row.
fprintf('Plotting simulation results . . .\n')

figure
subplot(2,4,1), plot(t,xinv(:,1)*RADtoDEG,'k-')
hold on
plot(t,xfwd(:,1)*RADtoDEG,'r--')
axis([0.6 1 -40 100])
xlabel('time (sec)')
ylabel('q1 (deg)')

subplot(2,4,2), plot(t,xinv(:,2)*RADtoDEG,'k-')
hold on
plot(t,xfwd(:,2)*RADtoDEG,'r--')
axis([0.6 1 -40 100])
xlabel('time (sec)')
ylabel('q2 (deg)')

subplot(2,4,3), plot(t,xinv(:,3)*RADtoDEG,'k-')
hold on
plot(t,xfwd(:,3)*RADtoDEG,'r--')
axis([0.6 1 -40 100])
xlabel('time (sec)')
ylabel('q3 (deg)')

subplot(2,4,4), plot(t,xinv(:,4)*RADtoDEG,'k-')
hold on
plot(t,xfwd(:,4)*RADtoDEG,'r--')
axis([0.6 1 -120 20])
xlabel('time (sec)')
ylabel('q4 (deg)')

subplot(2,4,5), plot(t,Tinv(:,1),'k-')
% axis([0 1 -1 1])
xlabel('time (sec)')
ylabel('TKRz (Nm)')

subplot(2,4,6), plot(t,Tinv(:,2),'k-')
% axis([0 1 5 15])
xlabel('time (sec)')
ylabel('THRy (Nm)')

subplot(2,4,7), plot(t,Tinv(:,3),'k-')
% axis([0 1 5 15])
xlabel('time (sec)')
ylabel('THRx (Nm)')

subplot(2,4,8), plot(t,Tinv(:,4),'k-')
% axis([0 1 5 15])
xlabel('time (sec)')
ylabel('THRz (Nm)')

% figure
% subplot(2,4,1), plot(t,xinvp(:,1),'k-')
% % axis([0.6 1 0 8])
% xlabel('time (sec)')
% ylabel('q1Dt (rad/s)')
% 
% subplot(2,4,2), plot(t,xinvp(:,2),'k-')
% % axis([0 1 10 20])
% xlabel('time (sec)')
% ylabel('q2Dt (rad/s)')
% 
% subplot(2,4,3), plot(t,xinvp(:,3),'k-')
% % axis([0 1 15 25])
% xlabel('time (sec)')
% ylabel('q3Dt (rad/s)')
% 
% subplot(2,4,4), plot(t,xinvp(:,4),'k-')
% % axis([0 1 15 25])
% xlabel('time (sec)')
% ylabel('q4Dt (rad/s)')
% 
% subplot(2,4,5), plot(t,xinvp(:,5),'k-')
% % axis([0 1 -1 1])
% xlabel('time (sec)')
% ylabel('q1DDt (rad/s)')
% 
% subplot(2,4,6), plot(t,xinvp(:,6),'k-')
% % axis([0 1 5 15])
% xlabel('time (sec)')
% ylabel('q2DDt (rad/s)')
% 
% subplot(2,4,7), plot(t,xinvp(:,7),'k-')
% % axis([0 1 5 15])
% xlabel('time (sec)')
% ylabel('q3DDt (rad/s)')
% 
% subplot(2,4,8), plot(t,xinvp(:,8),'k-')
% % axis([0 1 5 15])
% xlabel('time (sec)')
% ylabel('q4DDt (rad/s)')

%--------------------------------------------------------------------------
% Check forward dynamic equations by verifying that total mechanical
% energy is conserved (i.e., remains constant) throughout a forward
% dynamic simulation when all non-conservative forces (i.e., TKRz, THRy,
% THRx, and THRz) are set = 0
fprintf('Performing total mechanical energy check . . .\n')

% Global flag to set all control torques to zero in function
% ForwardDynamics
check = 1;

% Re-run forward dynamic simulation
x0 = xinv(1,:)';
[t,xnrg] = ode45(@ForwardDynamics,tspan,x0,options);
% Note: If you make 'RelTol' looser at the default value of 1e-3, you will
% see that TE will start to drift slightly

% Calculate kinetic energy KE, potential energy PE, and total energy TE
KE = zeros(npts,1);
PE = zeros(npts,1);
TE = zeros(npts,1);

for i = 1:npts
    t0 = t(i,1);
    x0 = xnrg(i,:)';
    
    [KE0,PE0,TE0] = MechanicalEnergy(t0,x0);
    
    KE(i,1) = KE0;
    PE(i,1) = PE0;
    TE(i,1) = TE0;
end

% Plot mechanical energy results as a check.
% TE should remain constant.
figure
plot(t,KE,'r-',t,PE,'g-',t,TE,'b-')
legend('KE','PE','TE')
xlabel('time (sec)')
ylabel('energy (J)')

end

%==========================================================================
function Tinv = InverseDynamics(t,x,xDt)
%==========================================================================

% Unpack state and state derivative vectors
q1 = x(1,1);
q2 = x(2,1);
q3 = x(3,1);
q4 = x(4,1);
q1Dt = x(5,1); % or xDt(1,1)
q2Dt = x(6,1); % or xDt(2,1)
q3Dt = x(7,1); % or xDt(3,1)
q4Dt = x(8,1); % or xDt(4,1)
q1DDt = xDt(5,1);
q2DDt = xDt(6,1);
q3DDt = xDt(7,1);
q4DDt = xDt(8,1);

% Form inverse dynamic A matrix and b vector to solve A*y = b where
% y = [TKRz; THRy; THRx; THRz] as specified in the Autolev input file
% KickingModel.al.
Amati = zeros(4,4);
bveci = zeros(4,1);

%---------------------------------%
% PASTE YOUR Amati AND bveci HERE %
% Change bveci indices to (row,1)
%---------------------------------%

% Solve for y using linear algebra
y = Amati\bveci;

% Save inverse dynamic loads
Tinv = y;

end

%==========================================================================
function xDt = ForwardDynamics(t,x)
%==========================================================================

global degree pp Tfit Tcoefs check

% Unpack state vector
q1 = x(1,1);
q2 = x(2,1);
q3 = x(3,1);
q4 = x(4,1);
q1Dt = x(5,1);
q2Dt = x(6,1);
q3Dt = x(7,1);
q4Dt = x(8,1);

% Define specified joint torque controls for current time t.
Torques = zeros(4,1);

switch Tfit
    case 'spline'
        for i = 1:4
            Torques(i,1) = ppval(pp{i},t);
        end
        
    case 'poly'
        for i = 0:degree
            A(1,i+1) = t^i;
        end
        
        for i = 1:4
            y = Tcoefs(:,i);
            Torques(i,1) = A*y;
        end 
end

if check
    Torques = zeros(4,1);
end

TKRz = Torques(1,1);
THRy = Torques(2,1);
THRx = Torques(3,1);
THRz = Torques(4,1);

% Form forward dynamic A matrix and b vector to solve A*y = b where
% y = [q1DDt; q2DDt; q3DDt; q4DDt] as specified in the Autolev input file
% KickingModel.al.
Amatf = zeros(4,4);
bvecf = zeros(4,1);

%---------------------------------%
% PASTE YOUR Amatf AND bvecf HERE %
% Change bvecf indices to (row,1) %
%---------------------------------%

% Solve for y using linear algebra
y = Amatf\bvecf;

% Extract quantities from y vector
q1DDt = y(1,1);
q2DDt = y(2,1);
q3DDt = y(3,1);
q4DDt = y(4,1);

% Save state derivative vector
xDt = zeros(8,1);
xDt(1,1) = q1Dt;
xDt(2,1) = q2Dt;
xDt(3,1) = q3Dt;
xDt(4,1) = q4Dt;
xDt(5,1) = q1DDt;
xDt(6,1) = q2DDt;
xDt(7,1) = q3DDt;
xDt(8,1) = q4DDt;

end

%==========================================================================
function coefs = PolyFit(t,y,degree)
%==========================================================================

global npts

% Fit data y as a function of time t using a polynomial of specified degree
A = [ones(npts,degree+1)];

% Form A matrix
for i = 0:degree
    A(:,i+1) = t.^i;
end

% Form b vector
b = y;

% Solve A*x = b for x
x = A\b;

% Assign polynomial coefficients in y = a0+a1*t+a2*t^2+ . . .
coefs = x;

% Test the fit
% coefs
% yFit = A*x;
% plot(t,y,'k-',t,yFit,'ro')
% pause

end

%==========================================================================
function [KE,PE,TE] = MechanicalEnergy(t,x)
%==========================================================================

% Unpack state vector
q1 = x(1,1);
q2 = x(2,1);
q3 = x(3,1);
q4 = x(4,1);
q1Dt = x(5,1);
q2Dt = x(6,1);
q3Dt = x(7,1);
q4Dt = x(8,1);

% Calculate kinetic, potential, and total mechanical energy
%--------------------------------%
% PASTE YOUR KE, PE, and TE HERE %
%--------------------------------%

end

%============================================
% End of function KickingSimulations
%============================================
