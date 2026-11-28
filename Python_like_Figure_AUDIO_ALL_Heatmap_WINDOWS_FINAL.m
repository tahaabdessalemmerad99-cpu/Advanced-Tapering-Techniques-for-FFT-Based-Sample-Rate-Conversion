%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Python_like_Figure_AUDIO_ALL_Heatmap_WINDOWS_FINAL.m
% Code02
% FINAL VERSION
% - Real audio input
% - Fs_in extracted automatically from audio
% - Original paper tapers preserved
% - True Chebyshev implementation
% - True DDC implementation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



clc;
clear;
close all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% AUDIO INPUT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[fileName, pathName] = uigetfile('*.wav');

[file, Fs_in] = audioread( ...
    fullfile(pathName,fileName));

x = file(:,1);



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Fs_out = 96000;%96000

input_len = min(length(x),400000);

% For 44.1 kHz -> 96 kHz, the exact ratio is 320/147.
% Align the record length to the rational SRC ratio so that input and
% output have exactly the same duration and matching FFT-bin frequencies.
[p_ratio,q_ratio] = rat(Fs_out/Fs_in,1e-12);
input_len = floor(input_len/q_ratio)*q_ratio;
if input_len < 2
    error('Audio record is too short for the selected SRC ratio.');
end
output_len = (input_len/q_ratio)*p_ratio;

x = x(1:input_len);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% NORMALIZE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

x = x ./ max(abs(x));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% TAPER PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L =450; %Guitar:400,Stoeckfish:450,BAK:550, Bad_examples:100...7000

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
    (time_in >= start) & ...
    (time_in < stop);

time_out = (0:output_len-1)' / Fs_out;

mask_out = ...
    (time_out >= start) & ...
    (time_out < stop);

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

ylim([21.5 22.5]);% 20 .. 22.5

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

    % STFT-based upper-band leakage index over the first five seconds.
    % Correct one-sided weighting: double positive-frequency interior bins,
    % but do not double DC or the Nyquist bin (if present).
    idx_upper_stft = (F > Fs_in/2) & (F <= Fs_out/2);

    if ~any(idx_upper_stft)
        error('No STFT frequency bins found in the full upper band.');
    end

    one_sided_weights = 2*ones(size(F));
    one_sided_weights(1) = 1;  % DC
    if rem(nfft_out,2) == 0
        one_sided_weights(end) = 1; % Nyquist
    end

    weighted_stft_power = bsxfun(@times,abs(S).^2,one_sided_weights);

    upper_band_stft_energy = sum(weighted_stft_power(idx_upper_stft,:),'all');
    total_stft_energy = sum(weighted_stft_power,'all');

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

    ylim([21.5 22.5]);%20 .. 22.3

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
    ' SRC comparison (Audio)', ...
    'FontWeight','bold');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% QUANTITATIVE EVALUATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Study 1.1: Input vs Output (all six methods)
% Study 1.2: Each windowed output vs No-Taper output
% Study 1.3: Low-frequency window effect (800-900 Hz), at original FFT
%            bins and at interpolated between-bin DTFT sample locations
% Study 2:   STFT-based upper-band leakage index (first five seconds)

method_names = {'No Taper','Cosine','Hann','Blackman','Chebyshev','DDC'};
outputs = {output_naive, output_cosine, output_hann, ...
           output_blackman, output_cheb, output_ddc};
n_methods = numel(outputs);

% Frequency limits
if abs(Fs_in-44100) < 1
    f_nyquist_in = 22050;
else
    f_nyquist_in = Fs_in/2;
end
f_nyquist_out = Fs_out/2;
audible_lower = 20;
audible_upper = min(20000,f_nyquist_in);
near_lower = 20000;
near_upper = f_nyquist_in;

fprintf('\n============================================================\n');
fprintf('QUANTITATIVE SRC EVALUATION\n');
fprintf('Input Fs: %.3f Hz | Output Fs: %.3f Hz\n',Fs_in,Fs_out);
fprintf('Input samples: %d | Output samples: %d\n',input_len,output_len);
fprintf('Input duration: %.12f s | Output duration: %.12f s\n', ...
    input_len/Fs_in,output_len/Fs_out);
fprintf('============================================================\n');

%% 1.1) SPECTRAL PRESERVATION: INPUT vs OUTPUT

[P_input_bins,F_bins] = one_sided_power(x,Fs_in,input_len);

EnergyRatio_Audible_pct = zeros(n_methods,1);
PSDDeviation_Audible_pct = zeros(n_methods,1);
EnergyRatio_NearNyquist_pct = zeros(n_methods,1);
PSDDeviation_NearNyquist_pct = zeros(n_methods,1);

mask_audible = (F_bins >= audible_lower) & (F_bins <= audible_upper);
mask_near = (F_bins > near_lower) & (F_bins <= near_upper);

for m = 1:n_methods
    [P_out,F_out] = one_sided_power(outputs{m},Fs_out,output_len);

    n_common_bins = numel(F_bins);
    if numel(F_out) < n_common_bins || ...
            max(abs(F_out(1:n_common_bins)-F_bins)) > 1e-8
        error('Common input/output FFT-bin grids do not match.');
    end

    P_out_common = P_out(1:n_common_bins);

    if any(mask_audible)
        input_audible_power = sum(P_input_bins(mask_audible));
        output_audible_power = sum(P_out_common(mask_audible));

        EnergyRatio_Audible_pct(m) = ...
            100*output_audible_power/input_audible_power;
        PSDDeviation_Audible_pct(m) = ...
            100*sum(abs(P_out_common(mask_audible)-P_input_bins(mask_audible))) ...
            /input_audible_power;
    end

    if any(mask_near)
        input_near_power = sum(P_input_bins(mask_near));
        output_near_power = sum(P_out_common(mask_near));

        EnergyRatio_NearNyquist_pct(m) = ...
            100*output_near_power/input_near_power;
        PSDDeviation_NearNyquist_pct(m) = ...
            100*sum(abs(P_out_common(mask_near)-P_input_bins(mask_near))) ...
            /input_near_power;
    end
end

SpectralPreservation_InputOutput = table(method_names(:), ...
    EnergyRatio_Audible_pct,PSDDeviation_Audible_pct, ...
    EnergyRatio_NearNyquist_pct,PSDDeviation_NearNyquist_pct, ...
    'VariableNames',{'Method','AudibleBandEnergyRatio_pct', ...
    'AudibleBandPSDDeviation_pct','NearNyquistEnergyRatio_pct', ...
    'NearNyquistPSDDeviation_pct'});

fprintf('\n--- STUDY 1.1: INPUT vs OUTPUT ---\n');
fprintf('Audible band: %.0f Hz to %.0f Hz\n',audible_lower,audible_upper);
fprintf('Near-Nyquist band: %.0f Hz to %.0f Hz\n',near_lower,near_upper);
disp(SpectralPreservation_InputOutput);


%% 1.2) SPECTRAL PRESERVATION: WINDOW OUTPUT vs NO-TAPER OUTPUT
% This isolates the effect of each taper from the SRC operation.
% PSD deviation = 100*sum(abs(P_window-P_no_taper))/sum(P_no_taper).

[P_no_taper_bins,F_no_taper_bins] = ...
    one_sided_power(output_naive,Fs_out,output_len);

n_common_bins = numel(F_bins);
if numel(F_no_taper_bins) < n_common_bins || ...
        max(abs(F_no_taper_bins(1:n_common_bins)-F_bins)) > 1e-8
    error('No-Taper output FFT grid does not match the input FFT grid.');
end
P_no_taper_common = P_no_taper_bins(1:n_common_bins);

WindowVsNoTaper_PSDDeviation_Audible_pct = zeros(n_methods,1);
WindowVsNoTaper_PSDDeviation_NearNyquist_pct = zeros(n_methods,1);

for m = 1:n_methods
    [P_out,~] = one_sided_power(outputs{m},Fs_out,output_len);
    P_out_common = P_out(1:n_common_bins);

    if any(mask_audible)
        ref_power = sum(P_no_taper_common(mask_audible));
        if ref_power > 0
            WindowVsNoTaper_PSDDeviation_Audible_pct(m) = ...
                100*sum(abs(P_out_common(mask_audible) - ...
                             P_no_taper_common(mask_audible)))/ref_power;
        else
            WindowVsNoTaper_PSDDeviation_Audible_pct(m) = NaN;
        end
    end

    if any(mask_near)
        ref_power = sum(P_no_taper_common(mask_near));
        if ref_power > 0
            WindowVsNoTaper_PSDDeviation_NearNyquist_pct(m) = ...
                100*sum(abs(P_out_common(mask_near) - ...
                             P_no_taper_common(mask_near)))/ref_power;
        else
            WindowVsNoTaper_PSDDeviation_NearNyquist_pct(m) = NaN;
        end
    end
end

SpectralPreservation_WindowEffect = table(method_names(:), ...
    WindowVsNoTaper_PSDDeviation_Audible_pct, ...
    WindowVsNoTaper_PSDDeviation_NearNyquist_pct, ...
    'VariableNames',{'Method','AudibleBandPSDDeviation_vsNoTaper_pct', ...
    'NearNyquistPSDDeviation_vsNoTaper_pct'});

fprintf('\n--- STUDY 1.2: WINDOW OUTPUT vs NO-TAPER OUTPUT ---\n');
fprintf('Audible band: %.0f Hz to %.0f Hz\n',audible_lower,audible_upper);
fprintf('Near-Nyquist band: %.0f Hz to %.0f Hz\n',near_lower,near_upper);
disp(SpectralPreservation_WindowEffect);


%% 1.3) LOW-FREQUENCY WINDOW EFFECT: 800-900 Hz
% Both comparisons use the No-Taper output as the reference.
% A) Original FFT-bin locations.
% B) Interpolated between-bin DTFT sample locations using 10x zero-padding.
% Zero-padding samples the finite-record DTFT more densely; it does not
% create additional independent spectral resolution.

low_frequency_lower = 800;
low_frequency_upper = 900;
HR_FACTOR = 10;

mask_low_original_bins = ...
    (F_bins >= low_frequency_lower) & (F_bins <= low_frequency_upper);

if ~any(mask_low_original_bins)
    error('No original FFT bins found in the selected 800-900 Hz band.');
end

WindowVsNoTaper_PSDDeviation_OriginalBins_pct = zeros(n_methods,1);

for m = 1:n_methods
    [P_out,~] = one_sided_power(outputs{m},Fs_out,output_len);
    P_out_common = P_out(1:n_common_bins);

    ref_power = sum(P_no_taper_common(mask_low_original_bins));
    if ref_power > 0
        WindowVsNoTaper_PSDDeviation_OriginalBins_pct(m) = ...
            100*sum(abs(P_out_common(mask_low_original_bins) - ...
                         P_no_taper_common(mask_low_original_bins)))/ref_power;
    else
        WindowVsNoTaper_PSDDeviation_OriginalBins_pct(m) = NaN;
    end
end

% High-resolution DTFT sampling of the output signals.
[P_no_taper_hr,F_no_taper_hr] = ...
    one_sided_power(output_naive,Fs_out,HR_FACTOR*output_len);

n_common_hr = numel(F_no_taper_hr);
hr_index = (0:n_common_hr-1)';
is_between_bin = mod(hr_index,HR_FACTOR) ~= 0;
mask_between_low = ...
    (F_no_taper_hr >= low_frequency_lower) & ...
    (F_no_taper_hr <= low_frequency_upper) & is_between_bin;

if ~any(mask_between_low)
    error('No between-bin frequency points found in 800-900 Hz.');
end

WindowVsNoTaper_PSDDeviation_BetweenBins_pct = zeros(n_methods,1);

for m = 1:n_methods
    [P_out_hr,F_out_hr] = ...
        one_sided_power(outputs{m},Fs_out,HR_FACTOR*output_len);

    if numel(F_out_hr) ~= n_common_hr || ...
            max(abs(F_out_hr-F_no_taper_hr)) > 1e-8
        error('High-resolution output frequency grids do not match.');
    end

    ref_power = sum(P_no_taper_hr(mask_between_low));
    if ref_power > 0
        WindowVsNoTaper_PSDDeviation_BetweenBins_pct(m) = ...
            100*sum(abs(P_out_hr(mask_between_low) - ...
                         P_no_taper_hr(mask_between_low)))/ref_power;
    else
        WindowVsNoTaper_PSDDeviation_BetweenBins_pct(m) = NaN;
    end
end

LowFrequency_WindowEffect = table(method_names(:), ...
    WindowVsNoTaper_PSDDeviation_OriginalBins_pct, ...
    WindowVsNoTaper_PSDDeviation_BetweenBins_pct, ...
    'VariableNames',{'Method','OriginalFFT_Bins_PSDDeviation_pct', ...
    'BetweenFFT_Bins_PSDDeviation_pct'});

fprintf('\n--- STUDY 1.3: LOW-FREQUENCY WINDOW EFFECT (800-900 Hz) ---\n');
fprintf('Reference: No-Taper output for both comparisons.\n');
fprintf('Between-bin zero-padding factor: %d\n',HR_FACTOR);
fprintf('Original FFT-bin points: %d | Between-bin points: %d\n', ...
    sum(mask_low_original_bins),sum(mask_between_low));
disp(LowFrequency_WindowEffect);


%% 2) SPECTRAL SUPPRESSION: STFT-BASED UPPER-BAND LEAKAGE INDEX
% This is an analysis-dependent STFT leakage index, not a direct
% measurement of physical whole-record out-of-band energy.
% It is calculated over the first five seconds for every output, using
% identical STFT settings and correct one-sided spectral-energy weights.

FullBandSTFTResults = table(method_names(:), ...
    FullBandSTFTLeakage_pct, ...
    'VariableNames',{'Method','STFT_UpperBandLeakage_pct'});

fprintf('\n--- STUDY 2: STFT-BASED UPPER-BAND LEAKAGE ---\n');
fprintf('Analyzed duration: first %.2f seconds\n',stop-start);
fprintf('Frequency band: %.0f Hz < f <= %.0f Hz\n', ...
    f_nyquist_in,f_nyquist_out);
fprintf('Metric: one-sided upper-band STFT energy / total one-sided STFT energy (%%)\n');
disp(FullBandSTFTResults);

% Relative reduction of the STFT leakage index compared with No Taper.
% This is a reduction in the analysis index, not physical OOB energy.
STFTLeakageReduction_vsNoTaper_pct = zeros(n_methods,1);
reference_leakage = FullBandSTFTLeakage_pct(1);

if reference_leakage > 0
    STFTLeakageReduction_vsNoTaper_pct = ...
        100*(reference_leakage-FullBandSTFTLeakage_pct)/reference_leakage;
else
    STFTLeakageReduction_vsNoTaper_pct(:) = NaN;
end

SpectralSuppression_Comparison = table(method_names(:), ...
    FullBandSTFTLeakage_pct,STFTLeakageReduction_vsNoTaper_pct, ...
    'VariableNames',{'Method','STFT_UpperBandLeakage_pct', ...
    'STFT_LeakageIndexReduction_vsNoTaper_pct'});

fprintf('\n--- STFT LEAKAGE INDEX: COMPARISON WITH NO TAPER ---\n');
disp(SpectralSuppression_Comparison);

fprintf('\n============================================================\n');
fprintf('EVALUATION COMPLETE\n');
fprintf('============================================================\n');


%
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

