% =========================================================
%  ch03_doe_step_vs_prbs.m
%  QUBE-Servo 2 – Lab Experiment 3.1
%  "Step vs. PRBS Excitation"
%
%  Compares the information content (PSD, ETFE) of a step
%  and a PRBS input for identifying the QUBE-Servo 2.
%
%  Requires: qube_params.m, System Identification Toolbox
% =========================================================
clear; close all; clc;
qube_params;

%% --- True plant (white-box) for simulation ---
alpha  = kt / (Jeq * Rm);
beta   = kt * km / (Jeq * Rm);
G_true = tf(alpha, [1, beta]);
G_true_d = c2d(G_true, Ts, 'zoh');

rng(0);  % reproducible

%% --------------------------------------------------------
%  EXPERIMENT 1: Step Input  (2 V for 5 s)
% --------------------------------------------------------
N_step = round(5/Ts);
t_step = (0:N_step-1)' * Ts;
u_step = 2 * ones(N_step, 1);
y_step = lsim(G_true_d, u_step, t_step) + 0.5*randn(N_step,1);

%% --------------------------------------------------------
%  EXPERIMENT 2: PRBS  (order n=8, Tclk=0.05 s, amp=2 V)
% --------------------------------------------------------
n_prbs  = 8;                            % PRBS Order 
Tclk    = .05;                          % clock period [s]
period  = 2^n_prbs - 1;                 % 255 samples at clock rate
n_reps  = 3;                            % 3 full periods
N_prbs  = n_reps * period * round(Tclk/Ts);

% Generate PRBS at clock rate then upsample to Ts
reg = ones(1, n_prbs);                  % shift register (all ones)
prbs_clk = zeros(1, period);
for k = 1:period
    fb = xor(reg(end), reg(end-1));     % feedback taps for n=8
    prbs_clk(k) = reg(end);
    reg = [fb, reg(1:end-1)];
end
prbs_clk = 2*(prbs_clk - 0.5) * 2;     % map {0,1} -> {-2,+2} V

% Repeat and upsample
samps_per_clk = round(Tclk / Ts);
u_prbs = repmat(repelem(prbs_clk, samps_per_clk), 1, n_reps)';
N_prbs = length(u_prbs);
t_prbs = (0:N_prbs-1)' * Ts;
y_prbs = lsim(G_true_d, u_prbs, t_prbs) + 0.5*randn(N_prbs,1);

%% --------------------------------------------------------
%  PSD Comparison (Welch's method)
% --------------------------------------------------------
fs   = 1/Ts;
nfft = 1024;

[Puu_step, f_step] = pwelch(u_step, hann(nfft), nfft/2, nfft, fs);
[Puu_prbs, f_prbs] = pwelch(u_prbs, hann(nfft), nfft/2, nfft, fs);

figure('Name','Experiment 3.1 – PSD Comparison');
subplot(2,1,1);
semilogy(f_step, Puu_step, 'b-', f_prbs, Puu_prbs, 'r-', 'LineWidth',1.5);
xlabel('Frequency (Hz)'); ylabel('PSD (V^2/Hz)');
title('Input PSD – Step (blue) vs PRBS (red)');
legend('Step','PRBS'); grid on;

%% --------------------------------------------------------
%  ETFE Comparison
% --------------------------------------------------------
% ETFE = Y(omega) / U(omega) averaged over segments
data_step = iddata(y_step, u_step, Ts);
data_prbs = iddata(y_prbs, u_prbs, Ts);
etfe_step = etfe(data_step);
etfe_prbs = etfe(data_prbs);

% White-box Bode for reference
w = logspace(-1, 3, 500);
[mag_wb, phase_wb] = bode(G_true, w);
mag_wb   = squeeze(mag_wb);
phase_wb = squeeze(phase_wb);

subplot(2,1,2);
% Use bodeplot for simplicity
h = bodeplot(etfe_step,'b', etfe_prbs,'r', G_true,'k--');
title('ETFE – Step (blue), PRBS (red), White-box (black dashed)');
grid on;

%% --------------------------------------------------------
%  Pre-lab answer: minimum Tclk to reach 10/tau rad/s
% --------------------------------------------------------
tau  = 1/beta;
f_required = (10/tau) / (2*pi);  % Hz
Tclk_min   = 1 / (2*f_required);

fprintf('=== Pre-lab Answer ===\n');
fprintf('  tau          = %.4f s\n', tau);
fprintf('  Require freq = %.2f Hz  (= 10/tau / 2pi)\n', f_required);
fprintf('  Tclk_min     = %.4f s\n', Tclk_min);
fprintf('  Chosen Tclk  = %.4f s  (%s)\n', Tclk, ...
        ternary(Tclk <= Tclk_min, 'OK', 'TOO LARGE – ETFE will deviate above ~10 rad/s'));

%% --------------------------------------------------------
%  PE check
% --------------------------------------------------------
fprintf('\n=== Persistency of Excitation Check ===\n');
fprintf('  PRBS order n = %d  ->  PE of order %d\n', n_prbs, 2*n_prbs);
fprintf('  ARX(2,2) needs PE >= na+nb = 4  =>  %s\n', ...
        mat2str(2*n_prbs >= 4));

% Helper -------------------------------------------------------
function s = ternary(cond, a, b)
    if cond; s = a; else; s = b; end
end
