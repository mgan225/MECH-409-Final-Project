%--------------------------------------------------------------------
% KickingModel.al
%--------------------------------------------------------------------

% SET UP PROBLEM
% --------------

SetDefaults(Autolev)
SetBasisSubscripts(x,y,z)
SetAutoOverWrite(On)

Newtonian N % nx> anterior, ny> superior, and nz> = nx> x ny>



% INVERSE DYNAMIC EQUATIONS
% -------------------------

Unknownsi=[TKRz,THRy,THRx,THRz]
Amati=Coef(Zero,Unknownsi)
bveci=-Exclude(Zero,Unknownsi)

% FORWARD DYNAMIC EQUATIONS
% -------------------------

Unknownsf=[q1'',q2'',q3'',q4'']
Amatf=Coef(Zero,Unknownsf)
bvecf=-Exclude(Zero,Unknownsf)

% MATLAB EQUATIONS
% ----------------

% Output inverse and forward dynamic A matrix and b vector
% along with KE, PE, and TE for use in Matlab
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
