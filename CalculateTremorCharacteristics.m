function tremor_char = CalculateTremorCharacteristics(trialcfg,ACC_channels,sb_name,diagnosis,cohort,demographics,tremor_char,fig_dir)
%% Filtering
trialcfg.channel     = ACC_channels;                    % ACC channels
trialcfg.detrend     = 'yes';                           % Detrend
trialcfg.demean      = 'yes';                           % Demean
trialcfg.bpfilter    = 'yes';                           % Bandpass filter                                              
trialcfg.bpfilttype  = 'firws';                         % Windowed sinc FIR filter
trialcfg.bpfreq      = [0.5 40];                        % Cut-off frequencies
ACC_preproc          = ft_preprocessing(trialcfg);

%% Extract principal component
[~,score,~]          = pca(ACC_preproc.trial{1}');      % Perform PCA
ACC_pca              = ACC_preproc;                     % Copy data frame               
ACC_pca.trial{1}     = score(:,1)';                     % Replace trial data with PCA
ACC_pca.label        = {'PCA'};                         % Rename label
%PlotSpectogram(ACC_pca,sb_name,fig_dir)

%% Convert units from volt to m/s²
% Ratio between Movella and BrainProducts:
% - Sensitivity of BrainProducts MR Acceleration sensor = 1450000
% microvolt per g (1 g = 9.81 m/s^2) (confirmed by calibration)
% - Sensitivty of Movella DOT sensor = 9.81 m/s2 per g (confirmed by calibration)
% Convert microvolt to m/s^2:
if strcmp(cohort,'Donders') | strcmp(cohort,'RET') | strcmp(cohort,'MINDPD')
    ratio = 9.81/1450000;
elseif strcmp(cohort,'Paris')
    ratio = 9.81/1450000*1000;                          % Convert milivolt to microvolt
elseif strcmp(cohort,'BAT')
    ratio = 1;
end
ACC_preproc.trial{1} = ACC_preproc.trial{1}*ratio;

%% Redefine to 5s segments
cfg             = [];
cfg.length      = 5;
cfg.overlap     = 0;
ACC_seg         = ft_redefinetrial(cfg,ACC_preproc);

%% Calculate power spectrum
cfg             = [];
cfg.method      = 'mtmfft';                         % Fast fourier transform
cfg.output      = 'pow';                            % Return power spectra
cfg.taper       = 'hanning';                        % Hanning taper
cfg.foi         = 0.5:0.2:40;                       % Frequencies of interest
PSD             = ft_freqanalysis(cfg,ACC_seg);

%% Sum power spectrum over 3 axes
PSD_sum             = PSD;
PSD_sum.powspctrm   = sum((PSD.powspctrm));
PSD_sum.label       = 'sum';

%% Calculate peak frequency and peak power 
if strcmp(sb_name,'sub-121') & strcmp(cohort,'MINDPD')
    idx_freq_range = find(PSD_sum.freq >= 2.5 & PSD_sum.freq <= 10);          % Define frequencies of interest
else
    idx_freq_range = find(PSD_sum.freq >= 3 & PSD_sum.freq <= 10);            % Define frequencies of interest
end
[peak_power, idx_peak_freq_range] = max(PSD_sum.powspctrm(idx_freq_range));   % Peak power and its index within frequency range
idx_peak_freq = idx_freq_range(idx_peak_freq_range);                          % Convert local index to global index in PSD.freq
peak_freq = PSD_sum.freq(idx_peak_freq);                                      % Get actual peak frequency value (Hz)

%% Calculate peak channel for FWHM
if (strcmp(sb_name,'sub-001') | strcmp(sb_name,'sub-021')) & strcmp(cohort,'RET')
    idx_freq_range = find(PSD.freq >= 3 & PSD.freq <= 7);                           % Define frequencies of interest
elseif strcmp(sb_name,'sub-121') & strcmp(cohort,'MINDPD')
    idx_freq_range = find(PSD.freq >= 2.5 & PSD.freq <= 7);                         % Define frequencies of interest
else
    idx_freq_range = find(PSD.freq >= 3 & PSD.freq <= 10);                          % Define frequencies of interest
end
[peak_power_channel, idx_linear] = max(PSD.powspctrm(:,idx_freq_range),[],'all');   % Find maximum power within all channels [value,index]
[nChan, nFreq] = size(PSD.powspctrm(:,idx_linear));
[peak_channel, idx_peak_freq_range] = ind2sub([nChan, nFreq], idx_linear);          % Convert linear index to subscripts
idx_peak_freq = idx_freq_range(idx_peak_freq_range);
peak_freq_channel = PSD.freq(idx_peak_freq);                                        % Peak frequency of channel with maximal power

%% Calculate FWHM of peak channel
PSD_peak_channel                = PSD;
PSD_peak_channel.powspctrm      = PSD.powspctrm(peak_channel,:);
PSD_peak_channel.label          = 'peak channel';

HWP = peak_power_channel/2;                                         % Half width power
tol = round(1/(PSD_peak_channel.freq(2)-PSD_peak_channel.freq(1)));                                                                                  % Tolerance of 1 Hz
idx_left_double = find(PSD_peak_channel.powspctrm(idx_peak_freq-tol:idx_peak_freq+tol) >= HWP,1,'first') + (idx_peak_freq-tol) - 1; % Last index where freq < HWP
if ~isempty(idx_left_double)
    freq1_double = PSD_peak_channel.freq(idx_left_double-1);                                                                     % Last freq < HWP
    freq2_double = PSD_peak_channel.freq(idx_left_double);                                                                       % Next freq
    p1_double = PSD_peak_channel.powspctrm(idx_left_double-1);                                                                   % Power at f1
    p2_double = PSD_peak_channel.powspctrm(idx_left_double);                                                                     % Power at f2
    HWP_border_left = freq1_double + ((HWP-p1_double)*(freq2_double-freq1_double)/(p2_double-p1_double));    % Linear interpolation between (f1,p1) and (f2,p2) to find frequency = HWP (left border)
else
    HWP_border_left = NaN;
end

idx_right_double = find(PSD_peak_channel.powspctrm(idx_peak_freq-tol:idx_peak_freq+tol) >= HWP,1,'last') + (idx_peak_freq-tol) - 1; % Last index where freq < HWP
if ~isempty(idx_right_double)
    freq1_double = PSD_peak_channel.freq(idx_right_double);                                                                      % First freq < HWP
    freq2_double = PSD_peak_channel.freq(idx_right_double+1);                                                                    % Next freq
    p1_double = PSD_peak_channel.powspctrm(idx_right_double);                                                                    % Power at f1
    p2_double = PSD_peak_channel.powspctrm(idx_right_double+1);                                                                  % Power at f2
    HWP_border_right = freq1_double + ((HWP-p1_double)*(freq2_double-freq1_double)/(p2_double-p1_double));   % Linear interpolation between (f1,p1) and (f2,p2) to find frequency = HWP (right border)
else
    HWP_border_right = NaN;
end

FWHM = HWP_border_right - HWP_border_left;

%% Calculate harmonic ratio 
second_harmonic_estimation = 2 * peak_freq;                                         % Estimate frequency of second harmonic [Hz]
second_harmonic_range = find(PSD_sum.freq >= second_harmonic_estimation - 1 ...     % Find frequency indices within +- 1 Hz range of estimated second harmonic
    & PSD_sum.freq <= second_harmonic_estimation + 1);
[second_harmonic_power,second_harmonic_idx] = max(PSD_sum.powspctrm(second_harmonic_range)); % Find maximum power within range
second_harmonic_idx = second_harmonic_range(second_harmonic_idx);                   % Get index of second harmonic
second_harmonic_freq = PSD_sum.freq(second_harmonic_idx);                           % Get frequency of second harmonic
HR = second_harmonic_power/peak_power;                                              % Calculate harmonic ratio

%% Mean Harmonic Power
num_harmonics = 4;                                                                  % Included fundamental frequency
higher_harmonic_powers = zeros(1, num_harmonics-1);                                 % Initialize array to store harmonic powers
higher_harmonic_freq = zeros(1, num_harmonics-1);                                   % Initialize array to store harmonic frequencies
freq_window = 0.5;                                                                  % Margin around estimated frequency of harmonics

% Loop over harmonics
for k = 2:num_harmonics
    estimated_freq = k * peak_freq;                                                 % k-th harmonic frequency
    idx_window = find(PSD_sum.freq >= (estimated_freq - freq_window) & ...          % Specify window
                      PSD_sum.freq <= (estimated_freq + freq_window));
    [peak_val, idx_peak_local] = max(PSD_sum.powspctrm(idx_window));                % Find highest peak within the window
    higher_harmonic_powers(k-1) = peak_val;                                         % Power of higher harmonic
    higher_harmonic_freq(k-1) = PSD_sum.freq(idx_window(idx_peak_local));           % Frequency of higher harmonic
end
MHP_total = mean(higher_harmonic_powers);
MHP_uncorr = log10(MHP_total);                                                      % Mean Harmonic Power
MHP = MHP_total/peak_power;

%% Plot power spectrum with tremor characteristics
figure, hold on
plot(PSD_sum.freq,PSD_sum.powspctrm,'LineWidth',2,'Color',[0.2 0.2 0.2])
plot(PSD.freq,PSD.powspctrm)
plot(PSD.freq,PSD.powspctrm(peak_channel,:),'LineWidth',2)
plot(HWP_border_left:0.01:HWP_border_right,repmat(HWP,length(HWP_border_left:0.01:HWP_border_right),1),'LineWidth',10,'Color',[0.2310,0.6660,0.1960])
scatter(peak_freq,peak_power,150,'filled','MarkerFaceColor',[0.5 0.5 0.5])
scatter(peak_freq_channel,peak_power_channel,150,'filled','MarkerFaceColor',[0.2310,0.6660,0.1960])
scatter(second_harmonic_freq,second_harmonic_power,150,'filled','MarkerFaceColor',[0.5 0.5 0.5])
xlabel('Frequency [Hz]','FontSize',14), ylabel('Power [(m/s²)²/Hz]','FontSize',14), xlim([0 40])
title(sb_name)
filename = [sb_name '_PSD'];
saveas(gcf, fullfile(fig_dir, filename),'png');
close(gcf)

%% -- Tremor stability index (TSI) ---
cfg             = [];
cfg.bpfilter    = 'yes';                                    % Bandpass filter
cfg.bpfilttype  = 'but';                                    % Butterworth filter
cfg.bpfiltdir   = 'twopass';                                % Forward and backward filtering (zero phase)
cfg.bpfreq      = [peak_freq-2 peak_freq+2];                % Frequency range
cfg.bpfiltord   = 2;                                        % Filter order
ACC_filt         = ft_preprocessing(cfg,ACC_pca);

time_zero_cross = [];                                       % Initialize vector
ACC_filt_trial = ACC_filt.trial{1};                           % Extract signal
fs = ACC_filt.fsample;                                       % Sampling frequency
for t = 1:(length(ACC_filt_trial)-1)                         % Loop over filtered signal
    if ((ACC_filt_trial(t+1)*ACC_filt_trial(t)) < 0) && (ACC_filt_trial(t) < 0)  % Check for zero-crossing (negative multiplication & negative t1-value)
        time_zero_cross = [time_zero_cross; t/fs];          % Save time-point of zero-crossing [s]
    end
end
instant_freq = 1./(time_zero_cross(2:end) - time_zero_cross(1:end-1));      % Calculate frequency between succesive zero crossings (f = 1/t)
freq_variation = diff(instant_freq);               % Calculate cycle-to-cyle frequency variation
TSI = iqr(freq_variation);                                                  % TSI = interquartile range of frequency variation

%% --- Coefficient of variation of interpeak interval (CVIPI) ---
% Detect postive and negative peaks with 0.1 s minimal peak distance
[pks_pos,locs_pos] = findpeaks(ACC_filt_trial,ACC_filt.time{1},'MinPeakDistance',0.1);
[pks_neg,locs_neg] = findpeaks(-ACC_filt_trial,ACC_filt.time{1},'MinPeakDistance',0.1);
pks_neg = -pks_neg; % Flip negative peaks

% Plot peak and zero-crossings detection (TSI)
% Fig = figure('Position', get(0,'Screensize'));
% plot(ACC_filt.time{1}, ACC_filt_trial)
% hold on
% plot(locs_pos, pks_pos, 'ro', 'MarkerSize', 8)
% plot(locs_neg, pks_neg, 'go', 'MarkerSize', 8)
% plot(ACC_filt.time{1}(1)+time_zero_cross,0, 'bo', 'MarkerSize', 4)
% xlabel('Time (s)'), ylabel('Acc [m/s²]')
% title(sb_name)
% filename = [sb_name '_peaks'];
% saveas(Fig, fullfile(fig_dir, filename), 'png');
% close(Fig)

interpeak_interval = diff(locs_pos);                                        % Calculate inter-peak interval
CVIPI = std(interpeak_interval)/mean(interpeak_interval);                   % Standard deviation/mean

%% Figures for abstract (RET-PD: sub-018)
% figure, hold on
% plot(PSD.freq,PSD.powspctrm(peak_channel,:),'LineWidth',3,'Color',[0.5,0.5,0.5])
% plot(PSD_sum.freq,PSD_sum.powspctrm,'LineWidth',3,'Color',[0.2 0.2 0.2])
% xlabel('Frequency [Hz]','FontSize',16), ylabel('Power [(m/s²)²/Hz]','FontSize',16), xlim([0 13])
% set(gca, 'FontSize', 16)
% legend('peak channel','sum','FontSize',12)
% saveas(gcf, '/project/3011164.01/Iris/PowerSpectrumExample','png');
% 
% figure, plot(ACC_filt.time{1}, ACC_filt_trial,'LineWidth',2,'Color',[0.2 0.2 0.2])
% xlim([40 42])
% set(gca, 'FontSize', 16)
% saveas(gcf, '/project/3011164.01/Iris/RawExample','png');
% 
% figure, hold on
% plot(PSD_sum.freq,PSD_sum.powspctrm,'LineWidth',3,'Color',[0.2 0.2 0.2])
% xlabel('Frequency [Hz]','FontSize',16), ylabel('Power [(m/s²)²/Hz]','FontSize',16), xlim([0 13])
% set(gca, 'FontSize', 16)
% saveas(gcf, '/project/3011164.01/Iris/PowerSpectrumExample_HR','png');

%% Amplitude variation
amplitude_variation = diff(pks_pos);
ASI = iqr(amplitude_variation)/median(pks_pos);

%% Slope fold ratio
[pks_pos,locs_pos] = findpeaks(ACC_pca.trial{1},ACC_pca.time{1},'MinPeakDistance',1/peak_freq*0.8);
[pks_neg,locs_neg] = findpeaks(-ACC_pca.trial{1},ACC_pca.time{1},'MinPeakDistance',1/peak_freq*0.8);
pks_neg = -pks_neg; % Flip negative peaks

% Fig = figure('Position', get(0,'Screensize'));
% plot(ACC_pca.time{1}, ACC_pca.trial{1})
% hold on
% plot(locs_pos, pks_pos, 'ro', 'MarkerSize', 8)
% plot(locs_neg, pks_neg, 'go', 'MarkerSize', 8)
% title(sb_name)
% filename = [sb_name '_SFR'];
% saveas(Fig, fullfile(fig_dir, filename), 'png');
% close(Fig)

slope_ascending = []; slope_descending = [];
pks = [locs_pos, locs_neg; pks_pos,pks_neg; repelem(1,length(locs_pos)),repelem(-1,length(locs_neg))]; % Combine minima and maxima in one matrix
[~,idx] = sort(pks(1,:)); % Sort minima and maxima based on time
pks_sorted = [pks(:,idx)]; % Apply sorting
for i = 2:(length(pks_sorted)-1)
    if pks_sorted(3,i) == 1 % Positive peak
        slope_ascending(i) = (pks_sorted(2,i)-pks_sorted(2,i-1))/(pks_sorted(1,i)-pks_sorted(1,i-1)); % Ascending slope
        slope_descending(i) = (pks_sorted(2,i+1)-pks_sorted(2,i))/(pks_sorted(1,i+1)-pks_sorted(1,i)); % Descending slope 
        pks_sorted(4,i) = max(abs(slope_ascending(i)/slope_descending(i)), abs(slope_descending(i)/slope_ascending(i))); % Ratio between slopes
    else
        pks_sorted(4,i) = NaN;
    end
end
SFR = median(pks_sorted(4,:),'omitnan');

%% Slope-fold ratio of peak channel
[pks_pos,locs_pos] = findpeaks(ACC_preproc.trial{1}(peak_channel,:),ACC_preproc.time{1},'MinPeakDistance',1/peak_freq*0.8);
[pks_neg,locs_neg] = findpeaks(-ACC_preproc.trial{1}(peak_channel,:),ACC_preproc.time{1},'MinPeakDistance',1/peak_freq*0.8);
pks_neg = -pks_neg; % Flip negative peaks

% Fig = figure('Position', get(0,'Screensize'));
% plot(ACC_preproc.time{1}, ACC_preproc.trial{1}(peak_channel,:))
% hold on
% plot(locs_pos, pks_pos, 'ro', 'MarkerSize', 8)
% plot(locs_neg, pks_neg, 'go', 'MarkerSize', 8)
% title(sb_name)
% filename = [sb_name '_SFR_peak_channel'];
% saveas(Fig, fullfile(fig_dir, filename), 'png');
% close(Fig)

slope_ascending = []; slope_descending = [];
pks = [locs_pos, locs_neg; pks_pos,pks_neg; repelem(1,length(locs_pos)),repelem(-1,length(locs_neg))]; % Combine minima and maxima in one matrix
[~,idx] = sort(pks(1,:)); % Sort minima and maxima based on time
pks_sorted = [pks(:,idx)]; % Apply sorting
for i = 2:(length(pks_sorted)-1)
    if pks_sorted(3,i) == 1 % Positive peak
        slope_ascending(i) = (pks_sorted(2,i)-pks_sorted(2,i-1))/(pks_sorted(1,i)-pks_sorted(1,i-1)); % Ascending slope
        slope_descending(i) = (pks_sorted(2,i+1)-pks_sorted(2,i))/(pks_sorted(1,i+1)-pks_sorted(1,i)); % Descending slope 
        pks_sorted(4,i) = max(abs(slope_ascending(i)/slope_descending(i)), abs(slope_descending(i)/slope_ascending(i))); % Ratio between slopes
    else
        pks_sorted(4,i) = NaN;
    end
end
SFR_peak_channel = median(pks_sorted(4,:),'omitnan');

%% Plot tremor power over time
% cfg             = [];
% cfg.method      = 'mtmconvol';                               % Fast fourier transform
% cfg.output      = 'pow';                                    % Return power spectra
% cfg.foi         = 0.5:0.2:25;                           % Frequencies of interest
% cfg.t_ftimwin   = 5 ./ cfg.foi;                             % Window length scales with frequency
% cfg.toi         = '50%';                                    % Time points (-1s to 10s, step = 0.1s)
% cfg.taper       = 'hanning';                                % Hanning taper
% cfg.keeptrials  = 'no';                                     % Average across trials
% TFR             = ft_freqanalysis(cfg,ACC_pca);
% 
% [~, idx] = min(abs(TFR.freq - peak_freq));
% power_over_time = squeeze(TFR.powspctrm(:,idx,:));
% figure, plot(TFR.time,power_over_time,'linewidth',2)
% xlabel('Time [s]'), ylabel('Tremor power [m/s²]²')
% filename = [sb_name '_power_over_time'];
% saveas(gcf, fullfile(fig_dir, filename), 'png');
% close(gcf)

%% Assign group
if strcmp(diagnosis,'DT') || strcmp(diagnosis,'TAWD')
    group = 'DTS';
elseif strcmp(diagnosis,'PD')
    group = 'PD';
else
    group = 'ETS';
end

%% Store results per subject
tremor_char_trial = {sb_name, cohort, diagnosis, group, demographics{:}, log10(peak_power), peak_freq, FWHM,TSI, HR, MHP_uncorr, MHP, CVIPI, SFR, SFR_peak_channel, ASI};
tremor_char = [tremor_char; tremor_char_trial];
end
