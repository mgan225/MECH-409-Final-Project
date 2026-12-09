% MECH 409 Course Project
% Solve for forward & inverse dynamics problem to show when mechanical
% energy is conserved
% run CourseProject.al

% Set up problem
SetDefaults(Autolev)
SetBasisSubscripts(x,y,z)
SetAutoOverwrite(On)
Degrees Off

Newtonian N % nx> is forward, ny> is upward, and nz> is right
Bodies  C, D, E % C torso, D right thigh, E right shank
Frames CR1, CR2 % intermediate frames

Mass C=mC, D=mD, E=mE
mC = 18
mD = 17
mE =  9

Inertia D, IDxx, IDyy, IDzz, 0, 0, 0
IDxx = 0.27809
IDyy = 0.10285
IDzz = 0.27809

Inertia E, IExx, IEyy, IEzz, 0, 0, 0
IExx = 0.1467
IEyy = 0.0288
IEzz = 0.1467

Constants g
g = 9.81 % m/s^2
Variables q{4}''
Variables TKRz, THRy, THRx, THRz
Points EK, DH


% Road Map - forward 
% “Free body”   Equation   Direction   Unknowns
% -----------   --------   ---------   --------
%      E         M_E_EK>      ez>      q1'', q2'', q3'', q4''
%     DE        M_DE_DH>      dx>      q1'', q2'', q3'', q4''
%     DE        M_DE_DH>      dy>      q1'', q2'', q3'', q4''
%     DE        M_DE_DH>      dz>      q1'', q2'', q3'', q4''

% 1. Rotation matrices
C_N = [0.9451641,-0.168248,0.2799238;0.1605056, 0.9857406, 0.05053088;-0.284434, -0.002830637,0.9586914]  % from Script1.al
Simprot(C, CR1, 3, q1)
Simprot(CR1, CR2, 1, q2)
Simprot(CR2, D, 2, q3)
Simprot(D, E, 3, q4)


% Rotational Kinematics
w_C_N> = 0> % C is fixed in N
w_CR1_C> = q1'*cz>
w_CR2_CR1> = q2'*cr1x>
w_D_CR2> = q3'*dy>
w_E_D> = q4'*ez>
w_D_N> = w_C_N> + w_CR1_C> + w_CR2_CR1> + w_D_CR2>
w_E_N> = w_D_N> + w_E_D>
alf_D_N> = Dt(w_D_N>, N)
alf_E_N> = Dt(w_E_N>, N)

% Translational Kinematics
p_DH_Do> = - 0.20 * dy> % [m]
p_Do_EK> = - 0.20 * dy>% [m]
p_EK_Eo> = - 0.21 * ey>% [m]
p_DH_Eo> = p_DH_Do> + p_Do_EK> + p_EK_Eo>
v_Do_N> = Dt(p_DH_Do>, N)
v_Eo_N> = Dt(p_DH_Eo>, N)
a_Do_N> = Dt(v_Do_N>, N)
a_Eo_N> = Dt(v_Eo_N>, N)

% Angular & Linear Momentum
L_D_N> = mD * v_Do_N>
L_E_N> = mE * v_Eo_N>
H_D_Do_N> = Dot(I_D_Do>>, w_D_N>)
H_E_Eo_N> = Dot(I_E_Eo>>, w_E_N>)

% Applied Forces and Torques
F_Do> = -mD*g*ny>
F_Eo> = -mE*g*ny>
M_DE_DH> = Cross(p_DH_Do>,F_Do>) + Cross(p_DH_Eo>,F_Eo>)+ THRx*dx> + THRy*dy> + THRz*dz>
M_E_EK> = Cross(p_EK_Eo>, F_Eo>) + TKRz*ez>

% Momentum Principles
Dt_L_D_N> = Dt(L_D_N>, N) %transport theorem
Dt_L_E_N> = Dt(L_E_N>, N) %transport theorem
Dt_H_D_Do_N> = Dt(H_D_Do_N>, N) %transport theorem
Dt_H_E_Eo_N> = Dt(H_E_Eo_N>, N) %transport theorem

Zero1> = Dt_H_E_Eo_N> - M_E_EK> + Cross(p_EK_Eo>, Dt_L_E_N>)
Zero2> = Dt_H_D_Do_N> - M_DE_DH> + Cross(p_DH_Eo>, Dt_L_E_N>) + Dt_H_E_Eo_N> + Cross(p_DH_Do>, Dt_L_D_N>)

% Dot Products
Zero[1] = Dot(Zero1>, ez>)
Zero[2] = Dot(Zero2>, dx>)
Zero[3] = Dot(Zero2>, dy>)
Zero[4] = Dot(Zero2>, dz>)

% Calculate total mechanical energy
KE = 0.5*mD*Dot(v_Do_N>, v_Do_N>) + 0.5*mE*Dot(v_Eo_N>, v_Eo_N>) +&
0.5*Dot(w_D_N>,Dot(I_D_Do>>,w_D_N>)) + 0.5*Dot(w_E_N>,Dot(I_E_Eo>>,w_E_N>))

PE = mD*g*Dot(p_DH_Do>, ny>) + mE*g*Dot(p_DH_Eo>, ny>)

TE = KE + PE



%% BJs Code %%
% INVERSE DYNAMIC EQUATIONS
Unknownsi=[TKRz,THRy,THRx,THRz]
Amati=Coef(Zero,Unknownsi)
bveci=-Exclude(Zero,Unknownsi)

% FORWARD DYNAMIC EQUATIONS
Unknownsf=[q1'',q2'',q3'',q4'']
Amatf=Coef(Zero,Unknownsf)
bvecf=-Exclude(Zero,Unknownsf)

% MATLAB EQUATIONS
TKRz=0
THRy=0
THRx=0
THRz=0
Input q1=0.1,q2=-0.5,q3=-0.3,q4=0.2
Input q1'=-0.5,q2'=-0.1,q3'=0.2,q4'=-0.4
Input tInitial=0,tFinal=1
Input integStp=0.01,absError=1.0e-5
Output Amati,bveci
Output Amatf,bvecf
Output t,KE,PE,TE
Unknowns = [q1'',q2'',q3'',q4'']
Ode(Zero,Unknowns) KickingModelEqns.m


% Road Map - inverse 
% “Free body”   Equation   Direction   Unknowns
% -----------   --------   ---------   --------
%      E         M_E_EK>      ez>         TKRz 
%     DE        M_DE_DH>      dx>         THRx
%     DE        M_DE_DH>      dy>         THRy
%     DE        M_DE_DH>      dz>         THRz


Save CourseProject.all