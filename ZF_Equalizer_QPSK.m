%% Zero Forcing Equalizer Simulation for QPSK (modulation/demodulation)
clc; clear; close all;

N = 1e4;                       % number of QPSK symbols (=> 2*N bits)
Eb_N0_dB = -3:35;              % Eb/N0 range in dB

% Generate random bits
ip = randi([0 1], 2*N, 1);

% QPSK Modulation (Gray coded mapping)
ip_reshape = reshape(ip, 2, N).';
symMap = (1/sqrt(2)) * ((2*ip_reshape(:,1)-1) + 1j*(2*ip_reshape(:,2)-1));
s = symMap;   % QPSK symbols

nErr = zeros(size(Eb_N0_dB));

for i = 1:length(Eb_N0_dB)
    % Rayleigh fading channel + AWGN
    n = 1/sqrt(2) * (randn(N,1) + 1j*randn(N,1));
    h = 1/sqrt(2) * (randn(N,1) + 1j*randn(N,1));

    % Received signal
    y = h.*s + 10^(-Eb_N0_dB(i)/20) * n;

    % Zero Forcing Equalization
    yHat = y ./ h;

    % QPSK Demodulation (decision based on real/imag sign)
    ipHat = zeros(2*N,1);
    ipHat(1:2:end) = real(yHat) > 0;  % bit 1
    ipHat(2:2:end) = imag(yHat) > 0;  % bit 2

    % Count errors
    nErr(i) = sum(ip ~= ipHat);
end

% BER Calculation
simBer = nErr / (2*N);
EbN0Lin = 10.^(Eb_N0_dB/10);
theoryBer = 0.5 * (1 - sqrt(EbN0Lin ./ (EbN0Lin + 1)));

% Plot Results
figure;
semilogy(Eb_N0_dB, theoryBer, 'b-', 'LineWidth', 2); hold on;
semilogy(Eb_N0_dB, simBer, 'mx-', 'LineWidth', 2);
axis([-3 35 1e-5 1]);
grid on;
legend('Rayleigh-Theory', 'Rayleigh-Simulation');
xlabel('Eb/No (dB)'); ylabel('Bit Error Rate');
title('BER for QPSK in Rayleigh Channel using ZF Equalizer');
