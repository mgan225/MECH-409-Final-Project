% MECH 409 Course Project
% Script 1: left-leg rotations -> torso orientation C_N for Script 2
% run Script1.al

% Set up problem
SetDefaults(Autolev)
SetBasisSubscripts(x,y,z)
SetAutoOverwrite(On)
Degrees Off

Newtonian N
Frames A, B, C, A1, CL1, CL2


% Rotation Matrix
SimpRot(N, A1, 1, 0.0076)
SimpRot(A1, A, 3, -0.0047)
SimpRot(A, B, 3, 0.1964)
SimpRot(B, CL1, 2, -0.2826)
SimpRot(CL1, CL2, 1, -0.0586)
SimpRot(CL2, C, 3, -0.3509)

C_N
