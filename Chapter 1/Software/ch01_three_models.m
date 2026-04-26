% =========================================================
%  ch01_three_models.m
%  QUBE-Servo 2 – Worked Example 1.1
%  "Three Models of the Same Motor"
%
%  Demonstrates white-box, grey-box, and black-box models
%  of the QUBE-Servo 2 speed dynamics and compares their
%  step responses.
%
%  Requires: qube_params.m, System Identification Toolbox
% =========================================================
clear; close all; clc;
qube_params;          % load physical parameters

%% --------------------------------------------------------
%  MODEL 1: White-Box (first principles)
%  G_WB(s) = (1/km) / ( (Jeq*Rm)/(kt*km)*s + 1 )
% --------------------------------------------------------
K_wb   = 1/km;                      % DC gain  [rad/s per V]
tau_wb = Jeq*Rm / (kt*km);          % time constant [s]
G_wb   = tf(K_wb, [tau_wb, 1]);

fprintf('--- White-Box Model ---\n');
fprintf('  K_dc = %.4f rad/s/V\n', K_wb);
fprintf('  tau  = %.4f s\n', tau_wb);

%% --------------------------------------------------------
%  Generate synthetic step-response data (2 V step)
%  True system = white-box + white measurement noise
% --------------------------------------------------------
rng(42);                            % reproducible noise
t_sim  = 0 : Ts : 2;                % 2 s at Ts = 2 ms
u_step = 2 * ones(size(t_sim));     % 2 V step input
y_true = lsim(G_wb, u_step, t_sim); % noise-free output
y_meas = y_true + 0.5*randn(size(y_true));  % add noise

%% --------------------------------------------------------
%  MODEL 2: Grey-Box
%  Same structure as G_WB but estimate Jeq from data.
%  We use a 1-D grid search here for transparency.
% --------------------------------------------------------
Jeq_grid  = linspace(0.5*Jeq, 2*Jeq, 500);
sse_grid  = zeros(size(Jeq_grid));
rmse_grid = zeros(size(Jeq_grid));

for k = 1:length(Jeq_grid)
    tau_k  = Jeq_grid(k)*Rm / (kt*km);
    G_k    = tf(K_wb, [tau_k, 1]);
    y_k    = lsim(G_k, u_step, t_sim);
    sse_grid(k) = sum((y_meas - y_k).^2);
    rmse_grid(k) = sqrt((1/length(y_meas))*sum((y_meas - y_k).^2));
end

[~, idx_sse]    = min(sse_grid);
[~, idx_rmse]   = min(rmse_grid);
Jeq_grey    = Jeq_grid(idx_sse);
tau_grey    = Jeq_grey*Rm / (kt*km);
G_grey      = tf(K_wb, [tau_grey, 1]);

fprintf('\n--- Grey-Box Model (Jeq estimated) ---\n');
fprintf('  Jeq_true  = %.4e kg.m^2\n', Jeq);
fprintf('  Jeq_est   = %.4e kg.m^2\n', Jeq_grey);
fprintf('  tau_est   = %.4f s\n', tau_grey);

%% --------------------------------------------------------
%  MODEL 3: Black-Box (ARX)
%  ARX(2,2,1) fitted with OLS from the same step data.
%  (Full OLS derivation in ch07_ols_arx.m)
% --------------------------------------------------------
N  = ceil(length(y_meas)/1);
na = 2; nb = 2; nk = 1;
n_start = max(na, nb+nk-1) + 1;     % first valid row index

% Build regressor matrix Phi
Phi = zeros(N - n_start + 1, na + nb);
for t = n_start : N
    row = t - n_start + 1;
    Phi(row, 1:na) = -y_meas(t-1 : -1 : t-na);
    Phi(row, na+1 : na+nb) = u_step(t-nk : -1 : t-nk-nb+1);
end
Y_vec = y_meas(n_start:N);

% Solving the Normal Equation
theta_bb = pinv(Phi)*Y_vec;            % Using pinv() for the psuedo-inverse
% theta_bb = Phi \ Y_vec;                % OLS using MATLAB's built in capability 
% theta_bb = lsqminnorm(Phi,Y_vec);      % Using MATLAB's Normal Equation Solver
% theta_bb = (Phi'*Phi) \ (Phi'*Y_vec);  % OLS explicity ran

a_bb = [1, theta_bb(1)', theta_bb(2)'];
b_bb = [0, theta_bb(3)', theta_bb(4)'];   % nk=1 zero delay pad
G_bb = tf(b_bb, a_bb, Ts, 'Variable','z^-1');
roots_bb = roots(a_bb);

fprintf('\n--- Black-Box ARX(2,2,1) Model ---\n');
fprintf('  theta = [a1, a2, b1, b2] = [%.4f  %.4f  %.4f  %.4f]\n', ...
        theta_bb(1), theta_bb(2), theta_bb(3), theta_bb(4))
fprintf('  Poles: %.4f    %.4f \n',roots_bb(1),roots_bb(2)); 

%% --------------------------------------------------------
%  COMPARE: Step responses on the same axis
% --------------------------------------------------------
t_plot = 0:Ts:1.5;
u_plot = 2*ones(size(t_plot));

y_wb  = lsim(G_wb,   u_plot, t_plot);
y_gr  = lsim(G_grey, u_plot, t_plot);
y_bbd = lsim(G_bb,   u_plot, t_plot);   % discrete model

% Finding RMSE of data:
q = length(t_plot); 
rmsedata = sqrt((1/length(y_meas(1:q)))*sum((y_meas(1:q) - y_bbd).^2));
fprintf('  RMSE of Fit Data =  %.4f \n',rmsedata)

figure('Name','Example 1.1 – Three Models');
plot(t_sim, y_meas, 'k.', 'MarkerSize', 4); hold on;
plot(t_plot, y_wb,  'b-',  'LineWidth', 2);
plot(t_plot, y_gr,  'r--', 'LineWidth', 2);
plot(t_plot, y_bbd, 'g-.',  'LineWidth', 2);
legend('Measured data','White-box','Grey-box','Black-box ARX', ...
       'Location','southeast');
xlabel('Time (s)'); ylabel('\omega_m (rad/s)');
% title('Example 1.1 – Three Models of the QUBE-Servo 2');
grid on;
