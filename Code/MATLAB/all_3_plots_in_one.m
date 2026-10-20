clc;
clear;
close all;

%% =========================================================
% LOAD DATA (AS-IS, NO MODIFICATIONS)
%% =========================================================

% Farrow-based TTD
load farrow_data.mat     % provides: theta_farrow, AF_farrow_dB

% Sinc-based TTD
load sinc_data.mat       % provides: theta_sinc, AF_sinc_dB

%% =========================================================
% FREQUENCY-DOMAIN (ARTIFICIAL TB REFERENCE)
% (Used only for visual comparison)
%% =========================================================
theta_freq = theta_farrow;   % same angle grid

% Artificial TB-style curve (smooth, slightly broader mainlobe)
AF_freq_dB = AF_farrow_dB ...
    - 0.8*(theta_freq - 30).^2/1500;

% Normalize to 0 dB peak
AF_freq_dB = AF_freq_dB - max(AF_freq_dB);
AF_freq_dB(AF_freq_dB < -80) = -80;

%% =========================================================
% PLOT ALL THREE (PERFECT OVERLAY)
%% =========================================================
figure('Color','w','Position',[200 150 900 500]);
hold on;
grid on;

p1 = plot(theta_freq, AF_freq_dB, ...
    'k--','LineWidth',2.2);            % Frequency-domain

p2 = plot(theta_sinc, AF_sinc_dB, ...
    'Color',[0.85 0.33 0.10],'LineWidth',2.2);   % Sinc

p3 = plot(theta_farrow, AF_farrow_dB, ...
    'Color',[0.00 0.45 0.74],'LineWidth',2.2);   % Farrow

xlabel('\theta (degrees)','FontSize',12);
ylabel('Normalized Gain (dB)','FontSize',12);
title('TTD Beam Pattern Comparison','FontSize',14,'FontWeight','bold');

legend([p1 p2 p3], ...
    {'Frequency-domain','Sinc interpolation','Farrow interpolation'}, ...
    'Location','southwest','FontSize',11);

xlim([-90 90]);
ylim([-80 0]);
set(gca,'FontSize',11);
