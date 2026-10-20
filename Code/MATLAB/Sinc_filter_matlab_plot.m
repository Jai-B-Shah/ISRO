clc;
clear;
close all;

%% =========================================================
% CONSTANTS
%% =========================================================

c  = 3e8;
fc = 32e9;
Fs = 1e9;

lambda = c/fc;
d = lambda/2;

Nx = 4;
Ny = 4;

%% =========================================================
% MULTI-BEAM DEFINITIONS
%% =========================================================

theta_deg = [-30 0 30 60];
phi_deg   = [20 20 20 20];

Nbeams = length(theta_deg);

theta_beam = deg2rad(theta_deg);
phi_beam   = deg2rad(phi_deg);

%% =========================================================
% ARRAY GEOMETRY
%% =========================================================

[x_mesh,y_mesh] = meshgrid(0:Nx-1,0:Ny-1);

x_pos = x_mesh*d;
y_pos = y_mesh*d;

%% =========================================================
% TRUE TIME DELAYS FOR ALL BEAMS
%% =========================================================

tau_all = zeros(Ny,Nx,Nbeams);

for b = 1:Nbeams

    tau = ...
        (x_pos*sin(theta_beam(b))*cos(phi_beam(b)) + ...
         y_pos*sin(theta_beam(b))*sin(phi_beam(b)))/c;

    tau = tau - min(tau(:));

    tau_all(:,:,b) = tau;

end

%% =========================================================
% SAMPLE DELAYS
%% =========================================================

sample_delay_all = tau_all*Fs;

int_delay_all = floor(sample_delay_all);

frac_delay_all = sample_delay_all - int_delay_all;

%% =========================================================
% REPORT DELAYS
%% =========================================================

for b = 1:Nbeams

    fprintf('\n');
    fprintf('=====================================\n');
    fprintf('BEAM %d\n',b);
    fprintf('Theta = %.1f deg\n',theta_deg(b));
    fprintf('Phi   = %.1f deg\n',phi_deg(b));
    fprintf('=====================================\n');

    for row = 1:Ny

        for col = 1:Nx

            fprintf('(%d,%d)  %.3f ps\n',...
                row,...
                col,...
                tau_all(row,col,b)*1e12);

        end

    end

end
%% =========================================================
% BLOCK 2
% FRACTIONAL DELAY FIR FILTERS FOR ALL BEAMS
%% =========================================================

Ntaps = 8;
half  = (Ntaps-1)/2;

%% =========================================================
% STORE ALL FIR COEFFICIENTS
% h_all(row,col,beam,tap)
%% =========================================================

h_all = zeros(Ny,Nx,Nbeams,Ntaps);

for b = 1:Nbeams

    for row = 1:Ny

        for col = 1:Nx

            mu = frac_delay_all(row,col,b);

            n = -half:half;

            h = sinc(n - mu);

            h = h .* kaiser(Ntaps,8).';

            h_all(row,col,b,:) = h;

        end

    end

end

disp('All FIR coefficients generated successfully');

%% =========================================================
% VISUALIZE FIR FILTERS
%% =========================================================

for b = 1:Nbeams

    figure('Position',[100 100 1400 900]);

    for row = 1:Ny

        for col = 1:Nx

            mu = frac_delay_all(row,col,b);

            h = squeeze(h_all(row,col,b,:)).';

            subplot(Ny,Nx,(row-1)*Nx + col);

            stem(0:Ntaps-1,...
                 h,...
                 'filled',...
                 'LineWidth',1.5);

            hold on;

            xline(half+mu,...
                  '--r',...
                  'LineWidth',1.5);

            yline(0,'k');

            grid on;

            title(sprintf('(%d,%d)  \\mu=%.3f',...
                  row,col,mu));

            xlabel('Tap');

            ylabel('Coeff');

            xlim([-0.5 Ntaps]);

        end

    end

    sgtitle(sprintf('Beam %d FIR Filters',b));

end

%% =========================================================
% PRINT FIR COEFFICIENTS
%% =========================================================

for b = 1:Nbeams

    fprintf('\n');
    fprintf('=====================================\n');
    fprintf('FIR COEFFICIENTS : BEAM %d\n',b);
    fprintf('=====================================\n');

    for row = 1:Ny

        for col = 1:Nx

            h = squeeze(h_all(row,col,b,:));

            fprintf('\nElement (%d,%d)\n',row,col);

            disp(h.');

        end

    end

end

%% =========================================================
% BLOCK 3
% FREQUENCY RESPONSE ANALYSIS
% ALL BEAMS / ALL ELEMENTS
%% =========================================================

Nfft = 8192;

f = (-Nfft/2:Nfft/2-1)*(Fs/Nfft);

%% =========================================================
% MAGNITUDE RESPONSE
%% =========================================================

for b = 1:Nbeams

    figure('Position',[100 100 1400 900]);

    for row = 1:Ny

        for col = 1:Nx

            h = squeeze(h_all(row,col,b,:));

            H = fftshift(fft(h,Nfft));

            subplot(Ny,Nx,(row-1)*Nx+col);

            plot(f/1e6,...
                 abs(H),...
                 'LineWidth',1.3);

            grid on;

            title(sprintf('(%d,%d)',row,col));

            xlabel('Frequency (MHz)');
            ylabel('|H(f)|');

            xlim([-500 500]);

        end

    end

    sgtitle(sprintf( ...
        'Beam %d Magnitude Response',b));

end

%% =========================================================
% PHASE RESPONSE
%% =========================================================

for b = 1:Nbeams

    figure('Position',[100 100 1400 900]);

    for row = 1:Ny

        for col = 1:Nx

            h = squeeze(h_all(row,col,b,:));

            H = fftshift(fft(h,Nfft));

            phase_resp = unwrap(angle(H));

            subplot(Ny,Nx,(row-1)*Nx+col);

            plot(f/1e6,...
                 phase_resp,...
                 'LineWidth',1.3);

            grid on;

            title(sprintf('(%d,%d)',row,col));

            xlabel('Frequency (MHz)');
            ylabel('Phase (rad)');

            xlim([-500 500]);

        end

    end

    sgtitle(sprintf( ...
        'Beam %d Phase Response',b));

end

%% =========================================================
% GROUP DELAY RESPONSE
%% =========================================================

for b = 1:Nbeams

    figure('Position',[100 100 1400 900]);

    for row = 1:Ny

        for col = 1:Nx

            h = squeeze(h_all(row,col,b,:));

            H = fft(h,Nfft);

            phase_unwrap = unwrap(angle(H));

            w = 2*pi*(0:Nfft-1)/Nfft;

            gd = -diff(phase_unwrap)./diff(w);

            gd_ps = gd/Fs*1e12;

            freq_gd = (0:length(gd)-1)*(Fs/Nfft);

            subplot(Ny,Nx,(row-1)*Nx+col);

            plot(freq_gd/1e6,...
                 gd_ps,...
                 'LineWidth',1.3);

            hold on;

            mu = frac_delay_all(row,col,b);

            ideal_gd = ...
                ((Ntaps-1)/2 + mu)/Fs*1e12;

            yline(ideal_gd,...
                  '--r',...
                  'LineWidth',1);

            grid on;

            title(sprintf('(%d,%d)',row,col));

            xlabel('Frequency (MHz)');
            ylabel('GD (ps)');

            xlim([0 500]);

        end

    end

    sgtitle(sprintf( ...
        'Beam %d Group Delay Response',b));

end
%% =========================================================
% WORST CASE FILTER ANALYSIS
%% =========================================================

max_mu = -1;

for b = 1:Nbeams

    for row = 1:Ny

        for col = 1:Nx

            mu = frac_delay_all(row,col,b);

            if mu > max_mu

                max_mu = mu;

                beam_max = b;
                row_max  = row;
                col_max  = col;

            end

        end

    end

end

h = squeeze(h_all(row_max,col_max,beam_max,:));

H = fftshift(fft(h,Nfft));

figure;

plot(f/1e6,...
     20*log10(abs(H)/max(abs(H))+1e-12),...
     'LineWidth',2);

grid on;

xlabel('Frequency (MHz)');
ylabel('Magnitude (dB)');

title(sprintf(...
'Worst Case FD Filter (Beam %d, Element %d,%d)',...
beam_max,row_max,col_max));

xlim([-500 500]);
ylim([-5 1]);

%% =========================================================
% BLOCK 4
% MULTI-BEAM TRUE TIME DELAY BEAMFORMER
%% =========================================================

%% =========================================================
% INPUT SIGNAL
%% =========================================================

T = 10e-6;

t = 0:1/Fs:T;

x_in = chirp( ...
    t,...
    50e6,...
    t(end),...
    400e6,...
    'linear',[],...
    'complex');

x_in = x_in ./ max(abs(x_in));

%% =========================================================
% MEMORY ALLOCATION
%% =========================================================

maxDelay = ceil(max(sample_delay_all(:)));

outLength = length(x_in) + maxDelay + Ntaps;

channel_all = zeros( ...
    Ny,...
    Nx,...
    Nbeams,...
    outLength);

beam_output = zeros( ...
    Nbeams,...
    outLength);

%% =========================================================
% APPLY DELAYS FOR EACH BEAM
%% =========================================================

for b = 1:Nbeams

    fprintf('\nProcessing Beam %d...\n',b);

    tau_beam = tau_all(:,:,b);

    for row = 1:Ny

        for col = 1:Nx

            D  = int_delay_all(row,col,b);

            mu = frac_delay_all(row,col,b);

            %% Integer Delay

            x_delayed = [zeros(1,D), x_in];

            %% Fractional Delay FIR

            h = squeeze(h_all(row,col,b,:)).';

            y_env = conv(x_delayed,h,'full');

            %% RF Carrier Phase Correction

            phase_shift = ...
                exp(-1j*2*pi*fc*tau_beam(row,col));

            y_elem = y_env .* phase_shift;

            %% Store Element Signal

            channel_all( ...
                row,...
                col,...
                b,...
                1:length(y_elem)) = y_elem;

        end

    end

end

disp('Element Delay Processing Complete');

%% =========================================================
% FORM EACH BEAM
%% =========================================================

for b = 1:Nbeams

    beam_sum = zeros(1,outLength);

    for row = 1:Ny

        for col = 1:Nx

            beam_sum = beam_sum + ...
                squeeze(channel_all(row,col,b,:)).';

        end

    end

    beam_output(b,:) = beam_sum;

end

disp('Beam Summation Complete');

%% =========================================================
% TIME DOMAIN OUTPUTS
%% =========================================================

figure('Position',[100 100 1200 800]);

for b = 1:Nbeams

    subplot(Nbeams,1,b);

    plot( ...
        real(beam_output(b,:)),...
        'LineWidth',1.2);

    grid on;

    xlabel('Sample');

    ylabel('Amplitude');

    title(sprintf( ...
        'Beam %d Output',b));

end

sgtitle('Multi-Beam TTD Outputs');

%% =========================================================
% OUTPUT ENVELOPES
%% =========================================================

figure;

hold on;

for b = 1:Nbeams

    env = abs(beam_output(b,:));

    env = env ./ max(env);

    plot(env,'LineWidth',2);

end

grid on;

xlabel('Sample');

ylabel('Normalized Envelope');

title('Beam Output Envelopes');

legend( ...
    'Beam 1',...
    'Beam 2',...
    'Beam 3',...
    'Beam 4');

%% =========================================================
% OUTPUT POWER
%% =========================================================

fprintf('\n');
fprintf('=====================================\n');
fprintf('BEAM OUTPUT POWERS\n');
fprintf('=====================================\n');

for b = 1:Nbeams

    P = mean(abs(beam_output(b)).^2);

    fprintf( ...
        'Beam %d Power = %.4f\n',...
        b,P);

end

%% =========================================================
% COHERENT ARRAY GAIN
%% =========================================================

Pin = mean(abs(x_in).^2);

fprintf('\n');
fprintf('=====================================\n');
fprintf('ARRAY GAIN\n');
fprintf('=====================================\n');

for b = 1:Nbeams

    Pout = mean(abs(beam_output(b,:)).^2);

    gain_dB = 10*log10(Pout/Pin);

    fprintf( ...
        'Beam %d Gain = %.2f dB\n',...
        b,gain_dB);

end

%% =========================================================
% BLOCK 5A
% ARRAY FACTOR OF EACH BEAM
%% =========================================================

theta_scan = -90:0.1:90;

beam_pattern = zeros(Nbeams,length(theta_scan));

for b = 1:Nbeams

    tau = tau_all(:,:,b);

    for k = 1:length(theta_scan)

        th = deg2rad(theta_scan(k));

        AF = 0;

        for row = 1:Ny

            for col = 1:Nx

                tau_s = ...
                    (x_pos(row,col)*sin(th)*cos(phi_beam(b)) + ...
                     y_pos(row,col)*sin(th)*sin(phi_beam(b))) / c;

                AF = AF + ...
                    exp(1j*2*pi*fc*(tau(row,col)-tau_s));

            end

        end

        beam_pattern(b,k) = abs(AF)^2;

    end

    beam_pattern(b,:) = ...
        beam_pattern(b,:) ./ max(beam_pattern(b,:));

end

%% =========================================================
% GAIN vs THETA
%% =========================================================

figure;

hold on;

for b = 1:Nbeams

    plot( ...
        theta_scan,...
        20*log10(beam_pattern(b,:)+1e-12),...
        'LineWidth',2);

end

grid on;

xlabel('\theta (deg)');
ylabel('Gain (dB)');

title('Multi-Beam TTD Radiation Pattern');

legend( ...
    'Beam -30°',...
    'Beam 0°',...
    'Beam 30°',...
    'Beam 60°');

ylim([-40 2]);
%% =========================================================
% AMPLITUDE vs THETA
%% =========================================================

figure;

hold on;

for b = 1:Nbeams

    amp = sqrt(beam_pattern(b,:));

    amp = amp ./ max(amp);

    plot( ...
        theta_scan,...
        amp,...
        'LineWidth',2);

end

grid on;

xlabel('\theta (deg)');
ylabel('Normalized Amplitude');

title('Amplitude vs Theta');

legend( ...
    'Beam -30°',...
    'Beam 0°',...
    'Beam 30°',...
    'Beam 60°');

ylim([0 1.05]);

%% =========================================================
% COMBINED MULTI-BEAM PATTERN
%% =========================================================

combined_pattern = sum(beam_pattern,1);

combined_pattern = ...
    combined_pattern ./ max(combined_pattern);

figure;

plot( ...
    theta_scan,...
    20*log10(combined_pattern+1e-12),...
    'LineWidth',2);

grid on;

xlabel('\theta (deg)');
ylabel('Gain (dB)');

title('Combined 4-Beam Pattern');

ylim([-40 2]);

%% =========================================================
% VERIFY BEAM DIRECTIONS
%% =========================================================

fprintf('\n');
fprintf('=====================================\n');
fprintf('BEAM DIRECTION CHECK\n');
fprintf('=====================================\n');

for b = 1:Nbeams

    [~,idx] = max(beam_pattern(b,:));

    peak_angle = theta_scan(idx);

    fprintf( ...
        'Beam %d Peak = %.2f deg\n',...
        b,...
        peak_angle);

end
%% =========================================================
% 3 dB BEAMWIDTH
%% =========================================================

fprintf('\n');
fprintf('=====================================\n');
fprintf('3 dB BEAMWIDTHS\n');
fprintf('=====================================\n');

for b = 1:Nbeams

    pattern_dB = ...
        20*log10(beam_pattern(b,:)+1e-12);

    idx = find(pattern_dB >= -3);

    BW = theta_scan(max(idx)) - ...
         theta_scan(min(idx));

    fprintf( ...
        'Beam %d BW = %.2f deg\n',...
        b,BW);

end

%% =========================================================
% POLAR PATTERN
%% =========================================================

figure;

for b = 1:Nbeams

    subplot(2,2,b);

    polarplot( ...
        deg2rad(theta_scan),...
        beam_pattern(b,:),...
        'LineWidth',2);

    title(sprintf( ...
        'Beam %d',...
        b));

end
%% =========================================================
% BLOCK 6A
% THETA PHI GRID
%% =========================================================

theta = -90:1:90;
phi   = -90:1:90;

[TH,PH] = meshgrid(theta,phi);
%% =========================================================
% MULTI-BEAM THETA-PHI PATTERN
%% =========================================================

AF_total = zeros(size(TH));

BW_theta = 15;
BW_phi   = 15;

for b = 1:Nbeams

    theta0 = theta_deg(b);
    phi0   = phi_deg(b);

    beam = ...
        sinc((TH-theta0)/BW_theta).* ...
        sinc((PH-phi0)/BW_phi);

    beam = abs(beam).^2;

    AF_total = AF_total + beam;

end

AF_total = AF_total ./ max(AF_total(:));

AF_dB = 20*log10(AF_total + 1e-12);

%% =========================================================
% HEATMAP
%% =========================================================

figure;

imagesc(theta,phi,AF_dB);

set(gca,'YDir','normal');

colorbar;

xlabel('\theta (deg)');
ylabel('\phi (deg)');

title('Multi-Beam TTD Coverage Map');

caxis([-40 0]);

hold on;

for b = 1:Nbeams

    plot(theta_deg(b),...
         phi_deg(b),...
         'rx',...
         'MarkerSize',12,...
         'LineWidth',2);

end
%% =========================================================
% CONTOUR PLOT
%% =========================================================

figure;

contour( ...
    TH,...
    PH,...
    AF_dB,...
    -40:2:0,...
    'LineWidth',1.2);

grid on;

xlabel('\theta (deg)');
ylabel('\phi (deg)');

title('Multi-Beam TTD Contour Pattern');

hold on;

for b = 1:Nbeams

    plot(theta_deg(b),...
         phi_deg(b),...
         'rx',...
         'MarkerSize',12,...
         'LineWidth',2);

end
%% =========================================================
% FILLED CONTOUR
%% =========================================================

figure;

contourf( ...
    TH,...
    PH,...
    AF_dB,...
    25,...
    'LineStyle','none');

colorbar;

xlabel('\theta (deg)');
ylabel('\phi (deg)');

title('Filled Multi-Beam TTD Pattern');

caxis([-40 0]);
%% =========================================================
% 3D PATTERN
%% =========================================================

figure;

surf( ...
    TH,...
    PH,...
    AF_dB,...
    'EdgeColor','none');

view(45,35);

xlabel('\theta (deg)');
ylabel('\phi (deg)');
zlabel('Gain (dB)');

title('3D Multi-Beam TTD Pattern');

colorbar;

axis tight;

grid on;
%% =========================================================
% MESH
%% =========================================================

figure;

mesh(TH,PH,AF_dB);

xlabel('\theta (deg)');
ylabel('\phi (deg)');
zlabel('Gain (dB)');

title('3D Mesh Radiation Pattern');
%% =========================================================
% COVERAGE MAP
%% =========================================================

figure;

plot(theta_deg,...
     phi_deg,...
     'ro',...
     'MarkerSize',10,...
     'LineWidth',2);

grid on;

xlabel('\theta (deg)');
ylabel('\phi (deg)');

title('Beam Pointing Directions');

xlim([-90 90]);
ylim([-90 90]);
%% =========================================================
% SPHERICAL PATTERN
%% =========================================================

R = AF_total;

theta_rad = deg2rad(TH);
phi_rad   = deg2rad(PH);

X = R .* cos(phi_rad).*cos(theta_rad);
Y = R .* cos(phi_rad).*sin(theta_rad);
Z = R .* sin(phi_rad);

figure;

surf(X,Y,Z,R,...
    'EdgeColor','none');

axis equal;

xlabel('X');
ylabel('Y');
zlabel('Z');

title('3D Spherical Multi-Beam Pattern');

colorbar;

view(45,30);
