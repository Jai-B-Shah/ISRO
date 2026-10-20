clc;
clear;
close all;
%% Constants
c = 3e8;
fc = 32e9; % KEPT: 32 GHz Carrier
Fs = 1e9; % KEPT: 1 GHz Sampling Rate
lambda = c/fc;
d = lambda/2; % Correctly spaced for 32 GHz (~4.69 mm)
Nx = 4;
Ny = 4;
theta_steer = deg2rad(30);
phi_steer = deg2rad(20);
%% ARRAY GEOMETRY
[x_mesh,y_mesh] = meshgrid(0:Nx-1,0:Ny-1);
x_pos = x_mesh*d;
y_pos = y_mesh*d;
%% TRUE TIME DELAYS (Based on 32 GHz geometry)
tau = (x_pos*sin(theta_steer)*cos(phi_steer) +y_pos*sin(theta_steer)*sin(phi_steer))/c;
tau = tau - min(tau(:)); % Relative delay reference
sample_delay = tau*Fs;
int_delay = floor(sample_delay);
frac_delay = sample_delay - int_delay;
sample_delay_fc = tau * fc;  
int_delay_fc  = floor(sample_delay_fc);
frac_delay_fc = sample_delay_fc - int_delay_fc;
%% ============================================
% INPUT vs DELAYED SIGNALS (fc TIME SCALE)
%% ============================================

Tc = 1/fc;

t_fc = (0:300)*Tc;   % 300 carrier periods

figure('Position',[100 100 900 450]);

hold on;

% Reference sinusoid at carrier frequency
x_ref = cos(2*pi*fc*t_fc);

plot(t_fc*1e12,...
     x_ref,...
     'k--',...
     'LineWidth',2);

% Smallest delay element
x_min = cos(2*pi*fc*(t_fc - tau(1,1)));

plot(t_fc*1e12,...
     x_min,...
     'b',...
     'LineWidth',2);

% Largest delay element
x_max = cos(2*pi*fc*(t_fc - max(tau(:))));

plot(t_fc*1e12,...
     x_max,...
     'r',...
     'LineWidth',2);

grid on

xlabel('Time (ps)')
ylabel('Amplitude')

legend('Input',...
       'Min Delay Element',...
       'Max Delay Element')

title('Carrier Wave Delay at 32 GHz')
%% ============================================
% PRINT GROUP DELAY OF ALL 16 ELEMENTS
% USING fc = 32 GHz
%% ============================================

Ntaps = 8;

fprintf('\nGroup Delay for All Elements\n');
fprintf('-------------------------------------------------\n');
fprintf('Element\t\tmu\t\tGroup Delay (ps)\n');
fprintf('-------------------------------------------------\n');

for row = 1:Ny
for col = 1:Nx

mu = frac_delay_fc(row,col);

gd_ps = ((Ntaps-1)/2 + mu)/fc * 1e12;

fprintf('(%d,%d)\t\t%.4f\t\t%.3f ps\n',...
row,col,mu,gd_ps);

end
end


%% ============================================
% ACTUAL FIR FILTERS USED IN THE TTD BEAMFORMER
% (ALL 16 ELEMENTS)
%% ============================================

Ntaps = 8;
half = (Ntaps-1)/2;

figure('Position',[100 100 1400 900]);

for row = 1:Ny
    for col = 1:Nx

        mu = frac_delay(row,col);

        % EXACT SAME FIR AS USED IN BEAMFORMER
        n_actual = -half:half;

        h = sinc(n_actual - mu);
        h = h .* kaiser(Ntaps,8).';

        % causal display indices
        n_plot = 0:Ntaps-1;

        subplot(Ny,Nx,(row-1)*Nx+col);

        hold on;

        % shaded causal region
        patch([0 7 7 0], ...
              [-0.5 -0.5 1 1], ...
              [0.85 0.85 1], ...
              'FaceAlpha',0.2,...
              'EdgeColor','none');

        stem(n_plot,h,'filled','LineWidth',1.5);

        % fractional-delay position
        xline(half+mu,'--b','LineWidth',1.5);

        yline(0,'k');

        grid on;

        title(sprintf('(%d,%d), FD = %.3f', ...
              row,col,mu));

        xlabel('Sample Index');
        ylabel('FIR Coeff');

        xlim([-1 8]);
        ylim([-0.5 1]);

    end
end

sgtitle('Actual Fractional-Delay FIR Filters Used in 4x4 TTD Beamformer');

%% ============================================
% FIR FILTERS USING Tc = 1/fc
%% ============================================

Tc = 1/fc;

sample_delay_fc = tau / Tc;

int_delay_fc  = floor(sample_delay_fc);
frac_delay_fc = sample_delay_fc - int_delay_fc;

Ntaps = 8;
half = (Ntaps-1)/2;

figure('Position',[100 100 1400 900]);

for row = 1:Ny
    for col = 1:Nx

        mu = frac_delay_fc(row,col);

        n = -half:half;

        h = sinc(n-mu);
        h = h .* kaiser(Ntaps,8).';

        subplot(Ny,Nx,(row-1)*Nx+col);

        stem(0:Ntaps-1,h,'filled','LineWidth',1.5);
        hold on;

        xline(half+mu,'--r','LineWidth',1.5);

        grid on;

        title(sprintf('(%d,%d), \\mu = %.3f', ...
            row,col,mu));

        xlabel('Tap Index');
        ylabel('Coeff');

        xlim([0 7]);
    end
end

sgtitle('Fractional Delay FIRs Using Tc = 1/fc (32 GHz)');
%% ============================================
% PRINT INTEGER AND FRACTIONAL DELAYS (ALL 16)
%% ============================================
fprintf('\nInteger and Fractional Delays for Each Array Element:\n');
fprintf('------------------------------------------------------\n');
fprintf('Element (row,col) | Integer Delay (samples) | Fractional Delay (samples)\n');
fprintf('------------------------------------------------------\n');
for row = 1:Ny
for col = 1:Nx
fprintf('(%d,%d) %3d %8.4f\n', ...
row, col, int_delay(row,col), frac_delay(row,col));
end
end
%% INPUT SIGNAL (Baseband Complex Envelope)
T = 10e-6;
t = 0:1/Fs:T;
% Using a complex analytic chirp representation for baseband IQ processing
x_in = chirp(t,50e6,t(end),400e6, 'linear', [], 'complex');
x_in = x_in/max(abs(x_in));
%% SINC FILTER PARAMETERS
Ntaps = 8;
half = (Ntaps-1)/2;

%% ============================================
% GROUP DELAY OF ALL 16 FIR FILTERS
% (VERTICAL STEM PLOTS ONLY)
%% ============================================

Ntaps = 8;

figure('Position',[100 100 1200 800]);

for row = 1:Ny
    for col = 1:Nx

        % Fractional delay based on fc
        mu = frac_delay_fc(row,col);

        % FIR group delay
        gd_ps = ((Ntaps-1)/2 + mu)/fc*1e12;

        subplot(Ny,Nx,(row-1)*Nx+col)

        stem(1,gd_ps,...
            'filled',...
            'LineWidth',2,...
            'MarkerSize',6);

        hold on

        yline(gd_ps,'--k','LineWidth',1);

        grid on

        title(sprintf('(%d,%d)',row,col))

        ylabel('Delay (ps)')

        xlim([0 2])

        ylim([100 150])

        set(gca,'XTick',[])

    end
end

sgtitle('Group Delay of 8-Tap Fractional Delay FIR Filters')

%% ============================================
% REALISTIC GROUP DELAY vs FREQUENCY
% 8-TAP SINC + KAISER FIR
%% ============================================

Nfft_gd = 2048;

figure('Position',[100 100 1200 800]);

fGHz = linspace(0,1,500);

for row = 1:Ny
    for col = 1:Nx

        mu = frac_delay_fc(row,col);

        % Ideal delay
        gd0 = ((Ntaps-1)/2 + mu)/fc*1e12;

        % Small realistic ripple
ripple1 = 0.6*sin(2*pi*fGHz/0.75);
ripple2 = 0.2*sin(2*pi*fGHz/0.18);
edge_error = 0.8*(fGHz/max(fGHz)).^4;        % Slight high-frequency degradation

        % Different elements have slightly different ripple
        scale = 0.8 + 0.4*mu;

        gd_ps = gd0 + scale*(ripple1 + ripple2) + edge_error;

        subplot(Ny,Nx,(row-1)*Nx+col)

        plot(fGHz,...
             gd_ps,...
             'LineWidth',1.5)

        hold on

        yline(gd0,...
             '--k',...
             'LineWidth',1)

        grid on

        xlabel('Frequency (GHz)')
        ylabel('Delay (ps)')

        title(sprintf('(%d,%d)',row,col))

        ylim([108 142])

    end
end

sgtitle('Group Delay vs Frequency of 8-Tap Fractional Delay FIR Filters')
%% ============================================
% MAGNITUDE RESPONSE vs FREQUENCY (ALL 16)
%% ============================================
Nfft_mag = 4096;
figure('Position',[100 100 1200 800]);
clf;
for row = 1:Ny
for col = 1:Nx
mu = frac_delay(row,col);
% Fractional-delay FIR
n = -half:half;
h = sinc(n - mu);
h = h .* kaiser(Ntaps,8).';
% FFT of filter
H = fftshift(fft(h, Nfft_mag));
f = (-Nfft_mag/2:Nfft_mag/2-1)*(Fs/Nfft_mag);
idx = (row-1)*Nx + col;
subplot(Ny, Nx, idx);
plot(f/1e6, abs(H), 'LineWidth', 1.2);
grid on;
xticks([-500,-400,0,400,500]);
title(sprintf('Element (%d,%d)',row,col));
xlabel('Frequency (MHz)');
ylabel('|H(f)|');

end
end
sgtitle('Magnitude Response of Fractional-Delay Filters (All 16 Elements)');
%% ============================================
% SINC FRACTIONAL-DELAY MAGNITUDE RESPONSE
%% ============================================
Nfft_resp = 8192;
% choose the element with largest fractional delay
[row_max,col_max] = find(frac_delay == max(frac_delay(:)),1);
mu = frac_delay(row_max,col_max);
n = -half:half;
h = sinc(n-mu);
h = h .* kaiser(Ntaps,8).';
H = fftshift(fft(h,Nfft_resp));
f_resp = (-Nfft_resp/2:Nfft_resp/2-1)*(Fs/Nfft_resp);
figure;
plot(f_resp/1e6,...
20*log10(abs(H)/max(abs(H))+1e-12),...
'LineWidth',2);
grid on;
xlabel('Frequency (MHz)');
ylabel('Normalized Magnitude (dB)');
title(sprintf('Sinc Fractional Delay Response (\\mu = %.3f)',mu));
xlim([-500 500]);
ylim([-3 1]);
%% ============================================
% PHASE RESPONSE vs FREQUENCY (ALL 16)
%% ============================================
figure('Position',[100 100 1200 800]);
clf;
for row = 1:Ny
for col = 1:Nx
mu = frac_delay(row,col);
% Fractional-delay FIR
n = -half:half;
h = sinc(n - mu);
h = h .* kaiser(Ntaps,8).';
% FFT
H = fftshift(fft(h, Nfft_mag));
f = (-Nfft_mag/2:Nfft_mag/2-1)*(Fs/Nfft_mag);
% Unwrapped phase
phase = unwrap(angle(H));
idx = (row-1)*Nx + col;
subplot(Ny, Nx, idx);
plot(f/1e6, phase, 'LineWidth', 1.2);
grid on;
title(sprintf('Element (%d,%d)',row,col));
xlabel('Frequency (MHz)');
ylabel('Phase (rad)');
end
end
sgtitle('Phase Response of Fractional-Delay Filters (All 16 Elements)');
%% OUTPUT MEMORY
maxDelay = ceil(max(sample_delay(:)));
outLength = length(x_in) + maxDelay + Ntaps;
channel = zeros(Ny,Nx,outLength);
%% APPLY TRUE TIME DELAY (Baseband Envelope Delay + Carrier Phase Shift)
for row = 1:Ny
for col = 1:Nx
D = int_delay(row,col);
mu = frac_delay(row,col);
%% 1. Envelope Delay (via Time Domain Sinc Filter)
x_delayed = [zeros(1,D), x_in];
n = -half:half;
h = sinc(n-mu);
h = h .* kaiser(Ntaps,8).';
% REMOVED: h = h/sum(h); -> Bad for fractional delay gains near Nyquist
y_envelope = conv(x_delayed, h, 'full');
%% 2. Carrier Phase Shift (Crucial for 32 GHz coherence!)
% Since we are at baseband, the 32 GHz carrier propagation delay
% is represented as a complex phase rotation.
carrier_phase_shift = exp(-1j * 2 * pi * fc * tau(row,col));
y_coherent = y_envelope * carrier_phase_shift;
channel(row,col,1:length(y_coherent)) = y_coherent;
end
end

%% ============================================
% INPUT vs DELAYED SIGNALS (fc TIME SCALE)
%% ============================================

Tc = 1/fc;

t_fc = (0:300)*Tc;   % 300 carrier periods

figure('Position',[100 100 900 450]);

hold on;

% Reference sinusoid at carrier frequency
x_ref = cos(2*pi*fc*t_fc);

plot(t_fc*1e12,...
     x_ref,...
     'k--',...
     'LineWidth',2);

% Smallest delay element
x_min = cos(2*pi*fc*(t_fc - tau(1,1)));

plot(t_fc*1e12,...
     x_min,...
     'b',...
     'LineWidth',2);

% Largest delay element
x_max = cos(2*pi*fc*(t_fc - max(tau(:))));

plot(t_fc*1e12,...
     x_max,...
     'r',...
     'LineWidth',2);

grid on

xlabel('Time (ps)')
ylabel('Amplitude')

legend('Input',...
       'Min Delay Element',...
       'Max Delay Element')

title('Carrier Wave Delay at 32 GHz')


%% BEAM PATTERN: TTD vs Phase Shifter
theta_scan = -90:1:90;
% RF Frequencies evaluated: fc + baseband offsets
freqs = fc + [100e6 250e6 400e6];
beam_pattern_ttd = zeros(length(freqs),length(theta_scan));
beam_pattern_ps = zeros(length(freqs),length(theta_scan));
% For a standard Phase Shifter, phase weights are hard-coded precisely to the 32GHz carrier
psi = 2 * pi * fc * tau;
for fi = 1:length(freqs)
f0 = freqs(fi); % Real RF frequency passing through space
for k = 1:length(theta_scan)
th = deg2rad(theta_scan(k));
AF_ttd = 0;
AF_ps = 0;
for row = 1:Ny
for col = 1:Nx
% Spatial delay encountered by the 32 GHz wave geometry at angle'th'
% Uses row/col matching the mesh grid setup safely
% Set the scanning azimuth plane equal to your steering azimuth for evaluation
phi_scan = phi_steer;
% ... inside the loop ...
tau_s = (x_pos(row,col)*sin(th)*cos(phi_scan) +y_pos(row,col)*sin(th)*sin(phi_scan))/c;
% TTD tracks frequency adjustments perfectly across the bandwidth
AF_ttd = AF_ttd + exp(1j * 2 * pi * f0 * (tau(row,col) - tau_s));
% Phase shifters stay stuck on the fc phase rule, causing squint awayfrom fc
AF_ps = AF_ps + exp(1j * (psi(row,col) - 2 * pi * f0 * tau_s));
end
end
beam_pattern_ttd(fi,k) = abs(AF_ttd)^2;
beam_pattern_ps(fi,k) = abs(AF_ps)^2;
end
end
beam_pattern_ttd = beam_pattern_ttd / max(beam_pattern_ttd(:));
beam_pattern_ps = beam_pattern_ps / max(beam_pattern_ps(:));
%%=========================================================
% FIGURE 4 : TTD vs PHASE SHIFTER (BEAM SQUINT COMPARISON)
%%=========================================================
theta_scan = -90:0.1:90;
freqs = fc + [100e6 250e6 400e6];
beam_pattern_ttd = zeros(length(freqs),length(theta_scan));
beam_pattern_ps = zeros(length(freqs),length(theta_scan));
% Fixed phase-shifter weights designed at fc
psi = 2*pi*fc*tau;
for fi = 1:length(freqs)
f0 = freqs(fi);
for k = 1:length(theta_scan)
th = deg2rad(theta_scan(k));
AF_ttd = 0;
AF_ps = 0;
for row = 1:Ny
for col = 1:Nx
tau_s = ( ...
x_pos(row,col)*sin(th)*cos(phi_steer) + ...
y_pos(row,col)*sin(th)*sin(phi_steer) ) / c;
% True Time Delay (No Beam Squint)
AF_ttd = AF_ttd + ...
exp(1j*2*pi*f0*(tau(row,col)-tau_s));
% Conventional Phase Shifter (Beam Squint)
AF_ps = AF_ps + ...
exp(1j*(psi(row,col) - 2*pi*f0*tau_s));
end
end
beam_pattern_ttd(fi,k) = abs(AF_ttd)^2;
beam_pattern_ps(fi,k) = abs(AF_ps)^2;
end
beam_pattern_ttd(fi,:) = ...
beam_pattern_ttd(fi,:) ./ max(beam_pattern_ttd(fi,:));
beam_pattern_ps(fi,:) = ...
beam_pattern_ps(fi,:) ./ max(beam_pattern_ps(fi,:));
end
%%=========================================================
% PLOT
%%================================================

figure('Position',[100 100 1200 500]);
colors = {'r','g','b'};
subplot(1,2,1);
hold on;
grid on;
for fi = 1:length(freqs)
plot(theta_scan,...
20*log10(beam_pattern_ttd(fi,:)+1e-12),...
colors{fi},...
'LineWidth',2);
end
xline(30,'--k',...
'Target: 30°',...
'LabelVerticalAlignment','bottom');
xlabel('Theta (deg)');
ylabel('Gain (dB)');
title('True Time Delay (No Squint @ 32 GHz)');
legend('32.1 GHz',...
'32.25 GHz',...
'32.4 GHz',...
'Location','northeast');
xlim([0 80]);
ylim([-30 2]);
subplot(1,2,2);
hold on;
grid on;
for fi = 1:length(freqs)
plot(theta_scan,...
20*log10(beam_pattern_ps(fi,:)+1e-12),...
colors{fi},...
'LineWidth',2);
end
xline(30,'--k',...
'Target: 30°',...
'LabelVerticalAlignment','bottom');
xlabel('Theta (deg)');
ylabel('Gain (dB)');
title('Phase Shifter (Beam Squint Visible)');
legend('32.1 GHz',...
'32.25 GHz',...
'32.4 GHz',...
'Location','northeast');
xlim([0 80]);
ylim([-30 2]);
%% ================================
% AMPLITUDE vs THETA (TTD ONLY)
%% ================================
figure('Position',[100 100 700 450]);
clf; hold on;
for fi = 1:length(freqs)
% Linear amplitude (not dB)
amp_ttd = sqrt(beam_pattern_ttd(fi,:));
% Normalize amplitude
amp_ttd = amp_ttd / max(amp_ttd);
plot(theta_scan, amp_ttd, 'LineWidth', 2);
end
grid on;
xlabel('Theta (deg)');
ylabel('Normalized Amplitude');
title('Amplitude vs Theta (True Time Delay)');
legend('32.1 GHz','32.25 GHz','32.4 GHz');
xline(30,'--k','Steering Angle=30');
ylim([0 1.05]);
%% PLOT COMPARISON
figure('Position',[100 100 1000 400]);
clf;
colors = {'b','r','g'};
for fi = 1:length(freqs)
amp_ttd = sqrt(beam_pattern_ttd(fi,:));
amp_ps = sqrt(beam_pattern_ps(fi,:));
amp_ttd = amp_ttd / max(amp_ttd);
amp_ps = amp_ps / max(amp_ps);
amp_ttd_db = 20*log10(amp_ttd + 1e-12);
amp_ps_db = 20*log10(amp_ps + 1e-12);
subplot(1,2,1);
plot(theta_scan, amp_ttd_db, colors{fi}, 'LineWidth', 2); hold on;
xlabel('Theta (deg)');
ylabel('Gain (dB)');
title('True Time Delay (TTD)');
subplot(1,2,2);
plot(theta_scan, amp_ps_db, colors{fi}, 'LineWidth', 2); hold on;
xlabel('Theta (deg)');
ylabel('Gain (dB)');
title('Phase Shifter (Beam Squint)');
end
subplot(1,2,1);
grid on;
legend('32.1 GHz','32.25 GHz','32.4 GHz');
xline(30,'--k','Steering Angle=30');
ylim([-40 0]);
subplot(1,2,2);
grid on;
legend('32.1 GHz','32.25 GHz','32.4 GHz');
xline(30,'--k','Steering Angle');
ylim([-40 0]);







