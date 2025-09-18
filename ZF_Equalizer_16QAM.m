%% Zero Forcing Equalizer Simulation for 16-QAM (modulation/demodulation)
clc; clear; close all;

N = 1e4;                       % number of 16-QAM symbols (4 bits/symbol)
Eb_N0_dB = -3:30;              % Eb/N0 range in dB

% Generate random bits
ip = randi([0 1], 4*N, 1);     % 4 bits per symbol

% 16-QAM Modulation (Gray mapping)
ip_reshape = reshape(ip, 4, N).';
% In-phase bits → 2 bits, Quadrature bits → 2 bits
I_bits = ip_reshape(:,1:2);
Q_bits = ip_reshape(:,3:4);

I = (2*I_bits(:,1)-1).*(2 - I_bits(:,2));   % Map {00,01,11,10} → {-3,-1,+1,+3}
Q = (2*Q_bits(:,1)-1).*(2 - Q_bits(:,2));

s = (I + 1j*Q)/sqrt(10);  % Normalization: average power = 1

nErr = zeros(size(Eb_N0_dB));

for i = 1:length(Eb_N0_dB)
    % Rayleigh fading channel + AWGN
    n = 1/sqrt(2) * (randn(N,1) + 1j*randn(N,1));
    h = 1/sqrt(2) * (randn(N,1) + 1j*randn(N,1));

    % Received signal
    y = h.*s + 10^(-Eb_N0_dB(i)/20) * n;

    % Zero Forcing Equalization
    yHat = y ./ h;

    % 16-QAM Demodulation (decision boundaries at ±2/sqrt(10), 0, ±2/sqrt(10))
    I_hat = real(yHat)*sqrt(10);
    Q_hat = imag(yHat)*sqrt(10);

    % Decision on I axis
    I_dec = zeros(N,2);
    I_dec(:,1) = I_hat > 0;   % MSB
    I_dec(:,2) = abs(I_hat) < 2; % LSB

    % Decision on Q axis
    Q_dec = zeros(N,2);
    Q_dec(:,1) = Q_hat > 0;   % MSB
    Q_dec(:,2) = abs(Q_hat) < 2; % LSB

    % Recombine bits
    ipHat = [I_dec Q_dec];
    ipHat = reshape(ipHat.', 4*N, 1);

    % Count errors
    nErr(i) = sum(ip ~= ipHat);
end

% BER Calculation
simBer = nErr / (4*N);

% Theoretical BER for 16-QAM in Rayleigh fading (approx.)
EbN0Lin = 10.^(Eb_N0_dB/10);
M = 16;
theoryBer = (3/(2*(M-1))) * (1 - sqrt(EbN0Lin./(EbN0Lin+1)));

% Plot Results
figure;
semilogy(Eb_N0_dB, theoryBer, 'b-', 'LineWidth', 2); hold on;
semilogy(Eb_N0_dB, simBer, 'mx-', 'LineWidth', 2);
axis([-3 30 1e-5 1]);
grid on;
legend('Rayleigh-Theory (approx.)', 'Rayleigh-Simulation');
xlabel('Eb/No (dB)'); ylabel('Bit Error Rate');
title('BER for 16-QAM in Rayleigh Channel using ZF Equalizer');
