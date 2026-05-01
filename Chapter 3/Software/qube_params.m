% =========================================================
%  qube_params.m
%  QUBE-Servo 2 physical parameters
%  Run this script (or call it) before any other chapter
%  script.  All subsequent scripts assume these variables
%  are in the workspace.
%
%  Reference: Quanser QUBE-Servo 2 User Manual, Table 2.2
% =========================================================

%% --- DC Motor ---
Rm = 8.4;           % Terminal resistance          [Ohm]
kt = 0.042;         % Torque constant              [N.m/A]
km = 0.042;         % Back-EMF constant            [V/(rad/s)]
Jm = 4.0e-6;        % Rotor inertia                [kg.m^2]
Lm = 1.16e-3;       % Rotor inductance (neglected) [H]

%% --- Load Hub ---
mh = 0.0106;        % Hub mass                     [kg]
rh = 0.0111;        % Hub radius                   [m]
Jh = 0.5*mh*rh^2;   % Hub inertia                  [kg.m^2]

%% --- Load Disk ---
md = 0.053;         % Disk mass                    [kg]
rd = 0.0248;        % Disk radius                  [m]
Jd = 0.5*md*rd^2;   % Disk inertia                 [kg.m^2]

%% --- Equivalent Inertia ---
Jeq = Jm + Jh + Jd;

%% --- Sample period (used throughout) ---
Ts = 0.002;         % Sample period                [s]

fprintf('QUBE parameters loaded.\n');
fprintf('  Jeq  = %.4e kg.m^2\n', Jeq);
fprintf('  tau  = %.4f s  (time constant Jeq*Rm / (kt*km))\n', Jeq*Rm/(kt*km));
fprintf('  K_dc = %.4f rad/s/V\n', 1/km);
