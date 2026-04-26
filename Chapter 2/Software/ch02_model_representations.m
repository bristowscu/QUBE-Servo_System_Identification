% =========================================================
%  ch02_model_representations.m
%  QUBE-Servo 2 – Worked Example 2.1
%  "Three Representations of the Motor"
%
%  Derives:
%    (a) Continuous-time transfer function G(s)
%    (b) State-space (A, B, C, D)
%    (c) ZOH discrete-time transfer function G(z)
%
%  Requires: qube_params.m, c2d_euler.m
% =========================================================
clear; close all; clc;
qube_params;

%% --------------------------------------------------------
%  (a)  Continuous-time transfer function
%       G(s) = alpha / (s + beta)
%            = (kt / (Jeq*Rm)) / (s + kt*km/(Jeq*Rm))
% --------------------------------------------------------
alpha = kt / (Jeq * Rm);          % numerator gain
beta  = kt * km / (Jeq * Rm);     % pole location

G_s = tf(alpha, [1, beta]);

fprintf('=== (a) Continuous-Time Transfer Function ===\n');
fprintf('  alpha = kt/(Jeq*Rm) = %.4f\n', alpha);
fprintf('  beta  = kt*km/(Jeq*Rm) = %.4f\n', beta);
fprintf('  Time constant tau = 1/beta = %.4f s\n', 1/beta);
fprintf('  DC gain K = alpha/beta = 1/km = %.4f rad/s/V\n', alpha/beta);
fprintf('  G(s) = %.4f / (s + %.4f)\n\n', alpha, beta);

%% --------------------------------------------------------
%  (b)  Continuous-time state-space  (SISO: x = omega_m)
%       dx/dt = A*x + B*u
%       y     = C*x + D*u
% --------------------------------------------------------
A_ct = -beta;
B_ct =  alpha;
C_ct =  1;
D_ct =  0;

sys_ss = ss(A_ct, B_ct, C_ct, D_ct);

fprintf('=== (b) State-Space Matrices (continuous) ===\n');
fprintf('  A = %.4f\n', A_ct);
fprintf('  B = %.4f\n', B_ct);
fprintf('  C = %.4f\n', C_ct);
fprintf('  D = %.4f\n\n', D_ct);

% Verify: tf(sys_ss) should match G_s
fprintf('  Verification: tf(ss) matches G(s)? ');
G_from_ss = tf(sys_ss);
if abs(G_from_ss.Numerator{1}(end) - alpha) < 1e-6
    fprintf('YES\n\n');
else
    fprintf('NO – check parameters\n\n');
end

%% --------------------------------------------------------
%  (c)  ZOH Discretisation at Ts = 0.002 s
% --------------------------------------------------------
sys_d = c2d(sys_ss, Ts, 'zoh');
Ad = sys_d.A;
Bd = sys_d.B;
Cd = sys_d.C;
Dd = sys_d.D;

G_z = tf(sys_d);   % pulse transfer function

fprintf('=== (c) ZOH Discrete-Time (Ts = %.4f s) ===\n', Ts);
fprintf('  Ad = exp(A*Ts) = %.6f\n', Ad);
fprintf('  Bd = %.6f\n', Bd);
fprintf('  Cd = %.4f, Dd = %.4f\n', Cd, Dd);
fprintf('  G(z) = %.4f / (z - %.4f)\n\n', ...
        G_z.Numerator{1}(end), -G_z.Denominator{1}(end));

% Stability check
p = pole(G_z);
fprintf('  Discrete pole z = %.6f  (|z| < 1? %s)\n\n', ...
        p, mat2str(abs(p) < 1));

%% --------------------------------------------------------
%  Manual ZOH formula verification
% --------------------------------------------------------
num_manual = (alpha/beta)*(1 - exp(-beta*Ts));
den_manual = - exp(-beta*Ts);
Ad_manual = exp(A_ct * Ts);
Bd_manual = (1/A_ct) * (Ad_manual - 1) * B_ct;
fprintf('  Manual ZOH check:\n');
fprintf('    TFd_num_manual = %.6f  (toolbox: %.6f)\n', num_manual, G_z.Numerator{1}(end));
fprintf('    TFd_den_manual = %.6f  (toolbox: %.6f)\n', - den_manual, - G_z.Denominator{1}(end));
fprintf('    Ad_manual = %.6f  (toolbox: %.6f)\n', Ad_manual, Ad);
fprintf('    Bd_manual = %.6f  (toolbox: %.6f)\n\n', Bd_manual, Bd);

%% --------------------------------------------------------
% Additional Discretization Methods (Forward Difference, Backward Difference, Tustin/Bilinear) 
% --------------------------------------------------------

% Euler Differences Using c2d_euler
sys_dfore = c2d_euler(sys_ss, Ts, 'forward');
sys_dbace = c2d_euler(sys_ss, Ts, 'backward');

% Tustin Using c2d
sys_dtust = c2d(sys_ss,Ts, 'tustin');

%% --------------------------------------------------------
%  Plot: Step responses of CT and DT models (should match)
% --------------------------------------------------------
t_ct = 0:1e-4:0.5;
t_dt = 0:Ts:0.5;
[y_ct, ~] = step(2*G_s,   t_ct);   % 2V step
[y_dt, ~] = step(2*G_z,   t_dt);
[y_dfore, ~] = step(2*sys_dfore, t_dt);
[y_dbace, ~] = step(2*sys_dbace, t_dt);
[y_dtust, ~] = step(2*sys_dtust, t_dt);

figure('Name','Example 2.1 – Model Representations');

% Time Response Plots
subplot(2,1,1);
plot(t_ct, y_ct, 'b-', 'LineWidth', 2); hold on;
stairs(t_dt, y_dt, 'r--', 'LineWidth', 1.5); 
stairs(t_dt, y_dfore, 'g:', 'LineWidth', 1.5); 
stairs(t_dt, y_dbace, 'm-.', 'LineWidth', 1.5); 
stairs(t_dt, y_dtust, 'k--', 'LineWidth', 1.5);
hold off;

legend('CT G(s)', 'DT G(z) ZOH', 'Forward Euler', 'Backward Euler', 'Tustin', ...
       'Location', 'southeast');
xlabel('Time (s)'); ylabel('\omega_m (rad/s)');
title('Step Response – Discretization Comparison');
grid on;

% Bode Plots
subplot(2,1,2);
bode(G_s, 'b-'); hold on;
bode(G_z, 'r--'); 
bode(sys_dfore, 'g:'); 
bode(sys_dbace, 'm-.'); 
bode(sys_dtust, 'k--');
hold off;

legend('G(s) (Continuous)', 'G(z) (ZOH)', 'Forward Euler', 'Backward Euler', 'Tustin', ...
       'Location', 'southwest');
title('Bode Diagram – Frequency Response Comparison');
grid on;

%% --------------------------------------------------------
%  Table of Errors
% --------------------------------------------------------
% Get the continuous response at the discrete time points
[y_ct, ~] = step(2*G_s, t_dt);

% Finding Errors
err_zoh = y_ct - y_dt;
err_fore = y_ct - y_dfore;
err_back = y_ct - y_dbace;
err_tust = y_ct - y_dtust;

% Finding RMSE
rmse_zoh  = sqrt(mean(err_zoh.^2));
rmse_fore = sqrt(mean(err_fore.^2));
rmse_back = sqrt(mean(err_back.^2));
rmse_tust = sqrt(mean(err_tust.^2));

% Tabulating 
Methods = {'ZOH'; 'Forward Euler'; 'Backward Euler'; 'Tustin'};
RMSE_Values = [rmse_zoh; rmse_fore; rmse_back; rmse_tust];

ErrorTable = table(Methods, RMSE_Values);
disp('=== Discretization Error Analysis (RMSE) ===');
disp(ErrorTable);