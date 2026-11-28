%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Python_like_Figure_ALL_WINDOWS_Heatmap.m
% Code03
% Faithful MATLAB translation of:
% example.py / taper.py / resamp.py
%
% WINDOWS:
% - No taper
% - Cosine
% - Hann
% - Blackman
% - Chebyshev
% - DDC
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc;
clear;
close all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% SYNTHETIC INPUT: exponentially decaying random noise every second
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

rng(4);  % Reproducible experiment
Fs_in  = 8000;
Fs_out = 96000;
input_len = 400000;

% Preserve exactly equal input/output durations and aligned FFT bins.
[p_ratio,q_ratio] = rat(Fs_out/Fs_in,1e-12);
input_len = floor(input_len/q_ratio)*q_ratio;
if input_len < 2
    error('Input record too short for the SRC ratio.');
end
output_len = (input_len/q_ratio)*p_ratio;

x = 2*rand(input_len,1) - 1;
time_in = (0:input_len-1)' / Fs_in;
envelope = exp(-40 * mod(time_in,1));
x = x .* envelope;

% Keep the same normalization as in the original audio experiment.
x = x ./ max(abs(x));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % TAPER PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = 1600; % Transition width = L*Fs_in/input_len = 9 Hz

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% TIME AXIS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

time_in = (0:input_len-1)' / Fs_in;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CREATE TAPERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

taper_naive = ones(input_len,1);

[taper_cosine,~] = ...
    get_taper('cosine',input_len,L);

[taper_hann,~] = ...
    get_taper('hann',input_len,L);

[taper_blackman,~] = ...
    get_taper('blackman',input_len,L);

[taper_cheb,~] = ...
    get_taper({'cheb',100},input_len,L);

[taper_ddc,~] = ...
    get_taper({'ddc',150},input_len,L);




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FFT SRC
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

output_naive = fft_resample( ...
    x,taper_naive,output_len);

output_cosine = fft_resample( ...
    x,taper_cosine,output_len);

output_hann = fft_resample( ...
    x,taper_hann,output_len);

output_blackman = fft_resample( ...
    x,taper_blackman,output_len);

output_cheb = fft_resample( ...
    x,taper_cheb,output_len);

output_ddc = fft_resample( ...
    x,taper_ddc,output_len);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DISPLAY REGION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

start = 0;
stop  = 5;
pad   = 0.05;

mask_in = ...
    (time_in >= start-pad) & ...
    (time_in < stop+pad);

time_out = (0:output_len-1)' / Fs_out;

mask_out = ...
    (time_out >= start-pad) & ...
    (time_out < stop+pad);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% STFT PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% STFT PARAMETERS - MATCHED TIME AND FREQUENCY RESOLUTION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Input signal: 44.1 kHz
nfft_in = 4096;
hop_in  = nfft_in/4;
win_in  = chebwin(nfft_in,150);

% Output signal: 96 kHz
nfft_out = round(nfft_in * Fs_out / Fs_in);
hop_out  = round(hop_in * Fs_out / Fs_in);
win_out  = chebwin(nfft_out,150);

% Display diagnostic information
fprintf('\n--- STFT PARAMETERS ---\n');

fprintf('Input window duration: %.4f ms\n', ...
    1000*nfft_in/Fs_in);

fprintf('Output window duration: %.4f ms\n', ...
    1000*nfft_out/Fs_out);

fprintf('Input frequency resolution: %.4f Hz\n', ...
    Fs_in/nfft_in);

fprintf('Output frequency resolution: %.4f Hz\n', ...
    Fs_out/nfft_out);

fprintf('Input hop duration: %.4f ms\n', ...
    1000*hop_in/Fs_in);

fprintf('Output hop duration: %.4f ms\n', ...
    1000*hop_out/Fs_out);



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIGURE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure('Color','w');

set(gcf,'Position',[100 100 1800 850]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (a) INPUT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

subplot(2,4,1);

input_half = x(1:min(length(x),5*Fs_in));

decimate = 20;

nBlocks = floor(length(input_half)/decimate);

chunks = reshape( ...
    input_half(1:nBlocks*decimate), ...
    decimate, ...
    nBlocks).';

low = min(chunks,[],2);

hi = max(chunks,[],2);

t_down = ...
    (0:nBlocks-1)' * decimate / Fs_in;

fill([t_down; flipud(t_down)], ...
     [low; flipud(hi)], ...
     [0.2 0.2 0.2], ...
     'EdgeColor','none');

xlim([0 5]);

ylim([-1 1]);

title('(a)');

xlabel('Time (s)');

ylabel('$x(n)$', ...
    'Interpreter','latex');

set(gca,'FontSize',11);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (b) INPUT SPECTROGRAM
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

subplot(2,4,5);

x_in_seg = x(mask_in);

[S1,F1,T1] = stft_nocenter( ...
    x_in_seg, ...
    Fs_in, ...
    nfft_in, ...
    hop_in, ...
    win_in);

T1 = T1 + start;

SdB1 = amp_to_db(S1);

SdB1 = SdB1 - max(SdB1(:));

SdB1(SdB1 < -150) = -150;

imagesc(T1,F1/1000,SdB1);

axis xy;

xlim([start stop]);
%---*-*-*-*-*-*-*-*-*-*-*-*-*-----**-*-*-*-*-*-*-*-*-*-*-*-*-

ylim([(Fs_in/2-500)/1000 (Fs_in/2+500)/1000]);

caxis([-150 0]);

colormap(gca,parula);

hold on;

patch([start stop stop start], ...
      [Fs_out/2000 Fs_out/2000 ...
       Fs_in/2000 Fs_in/2000], ...
      [0.85 0.85 0.85], ...
      'EdgeColor','none');

plot([start stop], ...
     [Fs_out/2000 Fs_in/2000], ...
     'r-', ...
     'LineWidth',0.7);

plot([stop start], ...
     [Fs_out/2000 Fs_in/2000], ...
     'r-', ...
     'LineWidth',0.7);

uistack(findobj(gca,'Type','image'),'top');

title('(b)');

xlabel('Time (s)');

ylabel('Frequency (kHz)');

set(gca,'FontSize',11);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

signals = {
    output_naive      '(c) No taper';
    output_cosine     '(d) Cosine';
    output_hann       '(e) Hann';
    output_blackman   '(f) Blackman';
    output_cheb       '(g) Chebyshev';
    output_ddc        '(h) DDC';
};

positions = [2 3 4 6 7 8];

% Full-band STFT leakage index for the band above the input Nyquist.
FullBandSTFTLeakage_pct = zeros(6,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT SPECTROGRAMS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for k = 1:6

    subplot(2,4,positions(k));

    y = signals{k,1};

    ttl = signals{k,2};

    y_seg = y(mask_out);

    [S,F,T] = stft_nocenter( ...
        y_seg, ...
        Fs_out, ...
        nfft_out, ...
        hop_out, ...
        win_out);

    T = T + start;

    % Full-band STFT leakage index:
    % complete band above input Nyquist up to output Nyquist.
    idx_upper_stft = (F > Fs_in/2) & (F <= Fs_out/2);

    if ~any(idx_upper_stft)
        error('No STFT frequency bins found in the full upper band.');
    end

    upper_band_stft_energy = sum(abs(S(idx_upper_stft,:)).^2,'all');
    total_stft_energy = sum(abs(S).^2,'all');

    if total_stft_energy <= 0
        error('Total STFT energy is zero; leakage index cannot be computed.');
    end

    FullBandSTFTLeakage_pct(k) = ...
        100*upper_band_stft_energy/total_stft_energy;

    SdB = amp_to_db(S);

    SdB = SdB - max(SdB(:));

    SdB(SdB < -150) = -150;

    imagesc(T,F/1000,SdB);

    axis xy;

    xlim([start stop]);
    %---*-*-*-*-*-*-*-*-*-*-*-*-*-----**-*-*-*-*-*-*-*-*-*-*-*-*-

    ylim([(Fs_in/2-500)/1000 (Fs_in/2+500)/1000]);

    caxis([-150 0]);

    colormap(gca,parula);

    hold on;

    yline(Fs_in/2000, ...
        'w-', ...
        'LineWidth',0.8);

    title(ttl);

    xlabel('Time (s)');

    ylabel('Frequency (kHz)');

    set(gca,'FontSize',11);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COLORBAR
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

cb = colorbar;

cb.Position = [0.93 0.12 0.02 0.75];

cb.Ticks = [-150 -100 -50 0];

cb.TickLabels = ...
    {'-150','-100','-50','0 dB'};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% GLOBAL TITLE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sgtitle( ...
    'SRC comparison (synthetic exponentially decaying noise)', ...
    'FontWeight','bold');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% QUANTITATIVE EVALUATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% The six methods are evaluated using three complementary analyses:
% 1) Real FFT bins: Input vs Output (spectral preservation).
% 2) Between-Bin points, 800-900 Hz:
%       a) Input vs Output.
%       b) Window Output vs No Taper Output.
% 3) Full-band STFT leakage index from the input Nyquist frequency
%    to the output Nyquist frequency, normalized by total STFT energy.

method_names = {'No Taper','Cosine','Hann','Blackman','Chebyshev','DDC'};
outputs = {output_naive, output_cosine, output_hann, ...
           output_blackman, output_cheb, output_ddc};

% Fundamental checks and frequency limits
if abs(Fs_in-44100) < 1
    f_nyquist_in = 22050;
else
    f_nyquist_in = Fs_in/2;
end
f_nyquist_out = Fs_out/2;
audible_upper = min(20000,0.9*f_nyquist_in); % Low/mid band for arbitrary Fs_in
near_lower = max(audible_upper, f_nyquist_in-200); % Last 200 Hz or non-overlapping upper band

fprintf('\n============================================================\n');
fprintf('QUANTITATIVE SRC EVALUATION\n');
fprintf('Input Fs: %.3f Hz | Output Fs: %.3f Hz\n',Fs_in,Fs_out);
fprintf('Input samples: %d | Output samples: %d\n',input_len,output_len);
fprintf('Input duration: %.12f s | Output duration: %.12f s\n', ...
    input_len/Fs_in,output_len/Fs_out);
fprintf('============================================================\n');

%% 1) REAL FFT-BIN ANALYSIS: INPUT vs OUTPUT
% Because the input and output durations are aligned, their FFT-bin
% frequency spacing is identical. Compare corresponding one-sided bins.

[P_input_bins,F_bins] = one_sided_power(x,Fs_in,input_len);
n_methods = numel(outputs);

EnergyRatio_Audible_pct = zeros(n_methods,1);
PSDDeviation_Audible_pct = zeros(n_methods,1);
EnergyRatio_NearNyquist_pct = zeros(n_methods,1);
PSDDeviation_NearNyquist_pct = zeros(n_methods,1);

mask_audible = (F_bins >= 20) & (F_bins <= audible_upper);
mask_near = (F_bins > near_lower) & (F_bins <= f_nyquist_in);

for m = 1:n_methods
    [P_out,F_out] = one_sided_power(outputs{m},Fs_out,output_len);

    % The 96 kHz output spectrum extends to 48 kHz, whereas the
    % 44.1 kHz input spectrum extends only to 22.05 kHz.
    % Compare the common frequency range (0 to input Nyquist) only.
    n_common_bins = numel(F_bins);

    if numel(F_out) < n_common_bins || ...
            max(abs(F_out(1:n_common_bins)-F_bins)) > 1e-8
        error('Common input/output FFT-bin grids do not match.');
    end

    P_out_common = P_out(1:n_common_bins);

    if any(mask_audible)
        df_bins = F_bins(2)-F_bins(1);
        EnergyRatio_Audible_pct(m) = ...
            100*(sum(P_out_common(mask_audible))*df_bins) / ...
                (sum(P_input_bins(mask_audible))*df_bins);
        PSDDeviation_Audible_pct(m) = ...
            100*sum(abs(P_out_common(mask_audible)-P_input_bins(mask_audible))) ...
            /sum(P_input_bins(mask_audible));
    end

    if any(mask_near)
        df_bins = F_bins(2)-F_bins(1);
        EnergyRatio_NearNyquist_pct(m) = ...
            100*(sum(P_out_common(mask_near))*df_bins) / ...
                (sum(P_input_bins(mask_near))*df_bins);
        PSDDeviation_NearNyquist_pct(m) = ...
            100*sum(abs(P_out_common(mask_near)-P_input_bins(mask_near))) ...
            /sum(P_input_bins(mask_near));
    end
end

RealFFTBinResults = table(method_names(:), ...
    EnergyRatio_Audible_pct,PSDDeviation_Audible_pct, ...
    EnergyRatio_NearNyquist_pct,PSDDeviation_NearNyquist_pct, ...
    'VariableNames',{'Method','AudibleBandEnergyRatio_pct', ...
    'AudibleBandPSDDeviation_pct','NearNyquistEnergyRatio_pct', ...
    'NearNyquistPSDDeviation_pct'});

fprintf('\n--- 1) REAL FFT BINS: INPUT vs OUTPUT ---\n');
fprintf('Audible band: 20 Hz to %.0f Hz\n',audible_upper);
fprintf('Near-Nyquist band: %.0f Hz to %.0f Hz\n',near_lower,f_nyquist_in);
disp(RealFFTBinResults);

%% 2) BETWEEN-BIN ANALYSIS: ONLY 800-900 Hz
% Zero-padding by HR_FACTOR provides a denser sampling of the finite-record
% DTFT. Points coinciding with original FFT bins are excluded.
% These are interpolated DTFT samples, not additional independent
% spectral-resolution bins.

HR_FACTOR = 10;
between_low_hz = 800;
between_high_hz = 900;

[P_input_hr,F_hr] = one_sided_power(x,Fs_in,HR_FACTOR*input_len);

% No Taper output is the 96 kHz reference for the window-effect comparison.
[P_no_taper_hr,F_no_taper_hr] = ...
    one_sided_power(output_naive,Fs_out,HR_FACTOR*output_len);

% Output is longer in frequency because its Nyquist frequency is higher.
% Its first n_common_hr samples share the input frequency grid.
n_common_hr = numel(F_hr);
if numel(F_no_taper_hr) < n_common_hr || ...
        max(abs(F_no_taper_hr(1:n_common_hr)-F_hr)) > 1e-8
    error('Common high-resolution input/output grids do not match.');
end
P_no_taper_hr_common = P_no_taper_hr(1:n_common_hr);

% Keep only 800-900 Hz and remove the original FFT-bin locations.
hr_index = (0:numel(F_hr)-1)';
is_between_bin = mod(hr_index,HR_FACTOR) ~= 0;
mask_between_800_900 = ...
    (F_hr >= between_low_hz) & ...
    (F_hr <= between_high_hz) & is_between_bin;

if ~any(mask_between_800_900)
    error('No between-bin frequency points found in 800-900 Hz.');
end

BetweenBin_InputVsOutput_EnergyRatio_pct = zeros(n_methods,1);
BetweenBin_InputVsOutput_PSDDeviation_pct = zeros(n_methods,1);
BetweenBin_WindowVsNoTaper_PSDDeviation_pct = zeros(n_methods,1);
df_hr = F_hr(2)-F_hr(1);

for m = 1:n_methods
    [P_out_hr,F_out_hr] = ...
        one_sided_power(outputs{m},Fs_out,HR_FACTOR*output_len);

    if numel(F_out_hr) < n_common_hr || ...
            max(abs(F_out_hr(1:n_common_hr)-F_hr)) > 1e-8
        error('Common high-resolution frequency grids do not match.');
    end

    P_out_hr_common = P_out_hr(1:n_common_hr);

    % Comparison A1: integrated band-power ratio, Input vs Output.
    input_band_power = ...
        sum(P_input_hr(mask_between_800_900))*df_hr;
    output_band_power = ...
        sum(P_out_hr_common(mask_between_800_900))*df_hr;

    BetweenBin_InputVsOutput_EnergyRatio_pct(m) = ...
        100*output_band_power/input_band_power;

    % Comparison A2: point-by-point PSD deviation, Input vs Output.
    BetweenBin_InputVsOutput_PSDDeviation_pct(m) = ...
        100*sum(abs(P_out_hr_common(mask_between_800_900) - ...
                     P_input_hr(mask_between_800_900))) ...
        /sum(P_input_hr(mask_between_800_900));

    % Comparison B: each 96 kHz output vs the 96 kHz No Taper output.
    % This measures the window effect; No Taper is zero by definition.
    BetweenBin_WindowVsNoTaper_PSDDeviation_pct(m) = ...
        100*sum(abs(P_out_hr_common(mask_between_800_900) - ...
                     P_no_taper_hr_common(mask_between_800_900))) ...
        /sum(P_no_taper_hr_common(mask_between_800_900));
end

BetweenBinResults = table(method_names(:), ...
    BetweenBin_InputVsOutput_EnergyRatio_pct, ...
    BetweenBin_InputVsOutput_PSDDeviation_pct, ...
    BetweenBin_WindowVsNoTaper_PSDDeviation_pct, ...
    'VariableNames',{'Method','InputVsOutput_EnergyRatio_pct', ...
    'InputVsOutput_PSDDeviation_pct', ...
    'WindowVsNoTaper_PSDDeviation_pct'});

fprintf('\n--- 2) BETWEEN-BIN ANALYSIS: 800-900 Hz ONLY ---\n');
fprintf('Zero-padding factor: %d | Between-bin points: %d\n', ...
    HR_FACTOR,sum(mask_between_800_900));
fprintf('Comparison A: Input (%.1f kHz) vs Output (%.1f kHz)\n', ...
    Fs_in/1000,Fs_out/1000);
fprintf('Comparison B: Window Output vs No Taper Output (%.1f kHz)\n', ...
    Fs_out/1000);
disp(BetweenBinResults);

%% 3) FULL-BAND STFT LEAKAGE: ABOVE INPUT NYQUIST
% This metric evaluates the complete band from the input Nyquist frequency
% to the output Nyquist frequency using the same output STFT settings for
% all six methods. It is an STFT-based leakage index, not a direct
% whole-record out-of-band energy measurement.

FullBandSTFTResults = table(method_names(:), ...
    FullBandSTFTLeakage_pct, ...
    'VariableNames',{'Method','FullBandSTFTLeakage_pct'});

fprintf('\n--- 3) FULL-BAND STFT LEAKAGE ---\n');
fprintf('Frequency band: %.0f Hz to %.0f Hz\n', ...
    Fs_in/2,Fs_out/2);
fprintf('Metric: upper-band STFT energy / total one-sided STFT energy (%%)\n');
disp(FullBandSTFTResults);

fprintf('\n============================================================\n');
fprintf('EVALUATION COMPLETE\n');
fprintf('============================================================\n');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function y = fft_resample(input,taper,output_len)

    input = input(:);
    taper = taper(:);

    input_len = length(input);

    ratio = output_len / input_len;

    input_f = fft(input);

    if ratio >= 1

        % Apply spectral taper
        input_f = input_f .* taper;

        % Initialize output spectrum
        output_f = zeros(output_len,1);

        if mod(input_len,2) == 0

            % EVEN input length

            % Copy DC and positive frequencies
            % excluding the Nyquist component
            pos_bins = input_len/2;

            output_f(1:pos_bins) = ...
                input_f(1:pos_bins);

            % Handle Nyquist component separately
            nyquist = input_f(input_len/2+1);

            % Split Nyquist into two equal parts
            output_f(input_len/2+1) = nyquist/2;

            output_f(output_len-input_len/2+1) = nyquist/2;

            % Copy negative frequencies
            neg_bins = input_len/2-1;

            if neg_bins > 0

                output_f(output_len-neg_bins+1:output_len) = ...
                    input_f(input_len-neg_bins+1:input_len);

            end

        else

            % ODD input length

            % Copy DC and positive frequencies
            pos_bins = (input_len+1)/2;

            output_f(1:pos_bins) = ...
                input_f(1:pos_bins);

            % Copy negative frequencies
            neg_bins = (input_len-1)/2;

            if neg_bins > 0

                output_f(output_len-neg_bins+1:output_len) = ...
                    input_f(input_len-neg_bins+1:input_len);

            end

        end

    else

        % Original downsampling branch (unchanged)

        pos_bins = floor((output_len+1)/2);

        neg_bins = floor((output_len-1)/2);

        output_f = zeros(output_len,1);

        output_f(1:pos_bins) = ...
            input_f(1:pos_bins);

        output_f(end-neg_bins+1:end) = ...
            input_f(end-neg_bins+1:end);

        output_f = output_f .* taper(1:output_len);

    end

    % Inverse FFT and amplitude correction
    y = ratio * real(ifft(output_f));

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [taper, meta] = get_taper(taper_spec, M, L)

    validateattributes(M, {'numeric'}, ...
        {'scalar','integer','positive','finite'});

    validateattributes(L, {'numeric'}, ...
        {'scalar','integer','positive','finite'});

    taper = zeros(M,1);
    meta = struct();

    if ischar(taper_spec) && strcmpi(taper_spec,'box')
        taper = ones(M,1);
        return;
    end

    if mod(M,2) == 0
        end_pos = M/2;
    else
        end_pos = (M+1)/2;
    end

    if L < 2 || L > end_pos
        error('Invalid transition length L.');
    end

    start_pos = end_pos - L + 1;

    taper(1:end_pos) = 1;

    [transition, meta] = ...
        get_taper_transition(taper_spec, M, L);

    taper(start_pos:end_pos) = transition(:);

    if mod(M,2) == 0

        taper(M/2+2:M) = taper(M/2:-1:2);

    else

        taper((M+3)/2:M) = taper((M+1)/2:-1:2);

    end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [transition,meta] = ...
    get_taper_transition(win_spec,M,L)

[S,meta] = ...
    get_window(win_spec,M,L);

transition = flipud(cumsum(S(:)));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [S,meta] = ...
    get_window(win_spec,M,L)

meta = struct();

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COSINE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ischar(win_spec)

    switch lower(win_spec)

        case 'cosine'

            n = (0:L-1)';

            S = sin(pi*n/(L-1));

        case 'hann'

            n = (0:L-1)';

            S = 0.5 - ...
                0.5*cos(2*pi*n/(L-1));

        case 'blackman'

            n = (0:L-1)';

            S = ...
                0.42 ...
              - 0.5*cos(2*pi*n/(L-1)) ...
              + 0.08*cos(4*pi*n/(L-1));

        otherwise

            error('Unknown window.');

    end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CHEB / DDC
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

elseif iscell(win_spec)

    type = lower(win_spec{1});

    R = win_spec{2};

    switch type

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % TRUE CHEBYSHEV
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        case 'cheb'

            order_m = L-1;

            sidelobes_R = 10^(R/20);

            x0 = ...
                cosh(acosh(sidelobes_R)/order_m);

            k = (0:order_m)';

            psi = x0 * cos(pi*k/L);

            T = zeros(size(psi));

            idx1 = abs(psi)<=1;

            idx2 = abs(psi)>1;

            T(idx1) = ...
                cos(order_m * acos(psi(idx1)));

            T(idx2) = ...
                cosh(order_m * acosh(abs(psi(idx2))));

            W = real(ifft(T));

            W = fftshift(W);

            W = abs(W);

            S = W(:);

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % TRUE DDC
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        case 'ddc'

            alpha = ...
                binary_search_alpha(R,L);

            n = (0:L-1)'/(L-1);

            S = ...
                exp(-alpha*n.^2) ...
                .* ...
                exp(-alpha*(1-n).^2);

        otherwise

            error('Unknown tuple window.');

    end

else

    error('Invalid window specification.');

end

S = S(:);

S = S ./ sum(S);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function alpha = ...
    binary_search_alpha(R,L)

target = 10^(-R/20);

low = 0;

high = 200;

for k = 1:80

    alpha = (low+high)/2;

    n = (0:L-1)'/(L-1);

    w = ...
        exp(-alpha*n.^2) ...
        .* ...
        exp(-alpha*(1-n).^2);

    val = min(w);

    if val > target

        low = alpha;

    else

        high = alpha;

    end

end

alpha = (low+high)/2;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [S,F,T] = ...
    stft_nocenter(x,fs,nfft,hop,win)

x = x(:);

win = win(:);

n_frames = ...
    floor((length(x)-nfft)/hop)+1;

n_freq = floor(nfft/2)+1;

S = zeros(n_freq,n_frames);

for k = 1:n_frames

    idx = ...
        (1:nfft) + (k-1)*hop;

    frame = x(idx).*win;

    X = fft(frame,nfft);

    S(:,k) = X(1:n_freq);

end

F = (0:n_freq-1)' * (fs/nfft);

T = ((0:n_frames-1)*hop)/fs;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function A = amp_to_db(S)

A = 20*log10(abs(S)+1e-12);

A(A < -150) = -150;

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ONE-SIDED PSD (PERIODOGRAM, POWER PER Hz)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [P,F] = one_sided_power(x,fs,nfft)

    x = x(:);
    N = length(x);

    if nfft < N
        error('nfft must be greater than or equal to signal length.');
    end

    % Two-sided periodogram PSD density (power/Hz).
    % Normalize by sampling frequency and original record length.
    X = fft(x,nfft);
    P = (abs(X).^2)/(fs*N);

    % Retain the non-negative frequencies.
    n_positive = floor(nfft/2)+1;
    P = P(1:n_positive);

    % Convert to a one-sided PSD.
    if rem(nfft,2) == 0
        if n_positive > 2
            P(2:end-1) = 2*P(2:end-1);
        end
    else
        if n_positive > 1
            P(2:end) = 2*P(2:end);
        end
    end

    F = (0:n_positive-1)'*(fs/nfft);

end



