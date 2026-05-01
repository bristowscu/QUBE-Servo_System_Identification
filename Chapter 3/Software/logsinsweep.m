clear; close all; clc;

% Frequency Sweep Parameters: 
fs = 20000;             % Sampling Frequency [Hz]
f_0 = 5;                % Initial Frequency [Hz]
f_1 = 50;               % Final Frequency [Hz]

% Time Vector Determination 
f_l = f_0:1:f_1;        % Arbitrary linear frequency approximation [Hz]
N_f = fs./f_l;          % Samples over frequency [~]
N = sum(N_f);           % Total Number of Samples [~]
t = (0:N-1)*(1/fs);     % Time Swept Vector [s]
T = t(end);

% Log Sine Sweep 
f = f_0*(f_1/f_0).^(t./T);
theta = ((2*pi*f_0*T))*((f_1/f_0).^(t./T) - 1)/log(f_1/f_0);
u = sin(theta);

% Plot Sweep 
subplot(3,1,1)
plot(t,u,'LineWidth',2,'Color','b');
title('Log Sine Sweep')
xlabel('Time [s]')
ylabel('Input Signal')
grid on 
subplot(3,1,2)
plot(t,f,'LineWidth',2,'Color','r')
title('Frequency vs. Time')
xlabel('Time [s]')
ylabel('Frequency [Hz]')
grid on
subplot(3,1,3)
plot(f_l,N_f,'LineWidth',2,'Color','g')
title('Samples vs. Frequency')
xlabel('Frequency [Hz]')
ylabel('Samples [~]')
grid on 