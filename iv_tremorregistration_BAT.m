%% Analyse tremor registration (BAT-study)
clear all, close all
addpath(genpath('O:\BAT\raw'))                                                  % Raw (tremor registration) data
addpath('O:\BAT\Scripts\fieldtrip-20240211')                                    % Fieldtrip toolbox
addpath('O:\BAT\Scripts')                                   
ft_defaults
%addpath('O:\BAT\Castor\Data')                                                   % Clinical data
fig_dir = 'O:\BAT\Analysis\PMG\Figures';                                        % Folder for figures
output_dir = 'O:\BAT\Analysis\PMG';                                             % Folder for output data 

fs_motion = 120;                                                                % Sampling frequency motion data [120 Hz]
fs_EMG = 1024;                                                                  % Sampling frequency EMG data [1024 Hz]
fs_ratio = fs_EMG/fs_motion;                                                    % Ratio between sampling frequencies
cohort = 'BAT';
tremor_char     = {'subject','cohort','diagnosis','group',...
    'age','sex','disease_duration','TRS_A','TRS_B','TRS_C','BFM_total','UPDRS_rest', 'UPDRS_postural','UPDRS_rigidity'...
    'log peak power','peak_freq','FWHM','TSI','HR','MHP_uncorr','MHP','CVIPI','SFR','SFR_peak_channel','ASI'};
visual_check_TFR = 'no';

%% Load Castor data
Castor_data = readtable('O:\BAT\Castor\BAT_0709\BAT_export_20260709.csv');          % Load data
Castor_IDs = Castor_data.ParticipantId;                                         % Get subject IDS (e.g. BAT001)
most_tremulous_side = Castor_data.PMG_most_tremulous;                           % Get most tremulous arm (left/right)
diagnoses = Castor_data.pat_diagnosis;

%% Loop over subjects
subjects = 1:40;
subjects(subjects == 16 | subjects == 25 | subjects == 26 | subjects == 37 | subjects == 39 ) = [];   % Exclusion/missing

%%
for sb = subjects
    sb_name = sprintf('sub-%03d',sb); 

    % Load EMG data with markers
    EMG_filename = sprintf('sub-%03d_ses-01_EMG.edf',sb);                           % Filename of EMG file
    events = ft_read_event(EMG_filename,'detectflank',[]);                          % Read markers
    events = events(~cellfun(@isempty,{events.value}));                             % Remove irrelevant rows

    % Define trial names
    if sb == 1 || sb == 2   % Different labels for sub-001 and sub-002
        trial_names = {'#4 Patient-specific posture (i'; '#4.1 Patient-specific posture '; '#4.2 Patient-specific posture '};   
    elseif sb == 15         % Wingbeating position is patient-specific posture 
        trial_names = {'#3 Wing batting';'#4.1 Patient-spec posture (if '; '#4.2 Patient-spec posture (if '};
    elseif sb == 17 || sb == 23 || sb == 35        % Wingbeating position is patient-specific posture
        trial_names = {'#3 Wing batting';'#3.1 Wing batting';'#3.2 Wing batting'};      
    else                    % Default
        trial_names = {'#4 Patient-spec posture (if no';'#4.1 Patient-spec posture (if '; '#4.2 Patient-spec posture (if '};
    end

    % Load Movella motion data depending on most tremulous side
    Castor_idx = find(strcmp(Castor_IDs,sprintf('BAT%03d',sb))); % Index in Castor data
    if strcmp(most_tremulous_side(Castor_idx),'Left')
        motion_filename = sprintf('sub-%03d_ses-01_location_leftdistal_motion.csv',sb);
    elseif strcmp(most_tremulous_side(Castor_idx),'Right')
        motion_filename = sprintf('sub-%03d_ses-01_location_rightdistal_motion.csv',sb);
    end
    motion = readmatrix(motion_filename);                                                  % Import motion data
    acc = motion(:,[14,15,16]);                                                                                     % Select acceleration columns

    %% Synchronise EMG and Movella data
    sync_sample_EMG = events(ismember({events.value},'#0 Quick movement for Sync')).sample;   % Time of quick movement in EMG data [samples]
    if sb ~= 7
        sync_time_EMG = sync_sample_EMG/fs_EMG;                                             % Time of quick movement in EMG data [sec]
    else
        sync_time_EMG = 11;                                                                 % sub-007: recording started saving at 12:51 min and quick movement at 13:02 min
    end
    
%     figure, plot(acc(1:sync_time_EMG * fs_motion * 1.8)), xlabel('Time (samples)')
    sync_sample_motion = return_sync_sample(sb);                                            % Sample where quick movement start in motion data
    sync_time_motion = sync_sample_motion/fs_motion;                                        % Time of quick movement in Movella data [sec]
    sync_time_diff = sync_time_EMG - sync_time_motion;                                      % Time difference between quick movement between EMG and Movellla [sec]

    %% Select trials to analyse
    trials_posturing = find(ismember({events.value}, trial_names([1, 2, 3])));                      % Find patient-specific posture trials

    % Ignore wrong labels (often practicing task)
    if sb == 1
        trials_posturing(trials_posturing == 23) = [];
    elseif sb == 5
        trials_posturing(trials_posturing == 7) = []; % Left hand
    elseif sb == 8
       trials_posturing(trials_posturing == 7 | trials_posturing == 8) = []; 
    elseif sb == 10
        trials_posturing(trials_posturing == 7) = [];
    elseif sb == 11
        trials_posturing(trials_posturing == 6 | trials_posturing == 7) = []; 
    elseif sb == 27
        trials_posturing(trials_posturing == 8) = [];
    elseif sb == 30
        trials_posturing(trials_posturing == 9 | trials_posturing == 19 | trials_posturing == 29) = []; 
    end

    if sb == 11 || sb == 13 || sb == 23 || sb == 33 || sb == 34 || sb == 35   % Artefacts in first trial
        trial = trials_posturing(2);                                                                    
    elseif sb == 38
        trial = trials_posturing(3);
    else                                    % Select first patient-specific posturing trial
        trial = trials_posturing(1);
    end

    %% Define trial
    trial_start_sample_motion   = sync_sample_motion + ceil((((events(trial).sample - sync_sample_EMG)/fs_EMG))*fs_motion);
    trial_end_sample_motion     = trial_start_sample_motion+20*fs_motion;                           % Trial duration = 20 s
    motion_data.label           = {'Acc_x';'Acc_y';'Acc_z'};
    motion_data.fsample         = fs_motion;
    motion_data.trial           = {acc(trial_start_sample_motion:trial_end_sample_motion,:)'};
    motion_data.time            = {linspace(0,(length(motion_data.trial{1})-1)/motion_data.fsample, length(motion_data.trial{1}))}; % Time vector

    % Check for NaN in data
    if sb == 17
        [row,col] = ind2sub(size(motion_data.trial{1}),find(isnan(motion_data.trial{1})));
       motion_data.trial{1}(row,col) = (motion_data.trial{1}(row,col-1)+motion_data.trial{1}(row,col+1))/2;
    end  
    if any(isnan(motion_data.trial{1}(:)))
        error('NaN detected in trial data! Stopping execution.');
    end

    % Filtering
    cfg = [];
    cfg.detrend         = 'yes';                % Remove linear trend
    cfg.demean          = 'yes';                % Baseline correction
    cfg.bpfilter        = 'yes';                % Bandpass filter
    cfg.bpfilttype      = 'firws';
    cfg.bpfreq          = [0.5 40];
    ACC_preproc         = ft_preprocessing(cfg,motion_data);

    % Extract principal component
    [coeff,score,latent] = pca(ACC_preproc.trial{1}');
    ACC_pca              = ACC_preproc;
    ACC_pca.trial{1}     = score(:,1)';
    ACC_pca.label        = {'PCA'};

    %% Plot spectogram
    if strcmp(visual_check_TFR,'yes')
        cfg             = [];
        cfg.output      = 'pow';                                % Compute power spectrum
        cfg.method      = 'mtmconvol';                          % Sliding window time-frequency analysis
        cfg.foi         = 0.5:0.2:16;                       % Frequencies of interest (0.5–16 Hz, in 0.2 Hz steps)
        cfg.t_ftimwin   = 5 ./ cfg.foi;                         % Window length scales with frequency
        cfg.toi         = '50%';                                % Time points (-1s to 10s, step = 0.1s)
        cfg.taper       = 'hanning';                            % Hanning taper
        cfg.keeptrials  = 'no';                                 % Average across trials
        TFR_ACC         = ft_freqanalysis(cfg, ACC_pca);

        figure, imagesc(TFR_ACC.time, TFR_ACC.freq, squeeze(TFR_ACC.powspctrm)) 
        axis xy, colormap(jet), colorbar
        xlabel('Time (s)'), ylabel('Frequency (Hz)')
        title(sb_name)
        spect_name = [sprintf('sub-%03d',sb) '_spectogram'];
        saveas(gcf, fullfile(fig_dir, spect_name), 'png');
        close(gcf)
    end

    %% Redefine to 5s segments
    cfg             = [];
    cfg.length      = 5;
    cfg.overlap     = 0;
    ACC_seg         = ft_redefinetrial(cfg, ACC_preproc);

    %% Calculcate power spectra
    cfg             = [];
    cfg.method      = 'mtmfft';             % Multitaper frequency transformation
    cfg.output      = 'pow';
    cfg.taper       = 'hanning';
    cfg.foi         = 0.5:0.2:40;
    PSD             = ft_freqanalysis(cfg,ACC_seg);

    %% Clinical data
    if diagnoses(Castor_idx)
        diagnosis = 'TAWD';
    else
        diagnosis = 'DT'; 
    end

    demographics = {Castor_data.pat_age(Castor_idx) Castor_data.pat_sex(Castor_idx) Castor_data.disease_duration(Castor_idx)...
        Castor_data.FTMTRS_subscoreA_BL(Castor_idx) Castor_data.FTMTRS_subscoreB_BL(Castor_idx) Castor_data.FTMTRS_subscoreC_BL(Castor_idx) Castor_data.BFMDRS_total_score_BL(Castor_idx) 'NA' 'NA' 'NA'};

    %% Calculate tremor characteristics
    tremor_char = CalculateTremorCharacteristics_BAT(PSD,ACC_preproc,ACC_pca,sb_name,diagnosis,cohort,demographics,tremor_char,fig_dir);
    fprintf(['\n' sb_name ' done \n'])
end

delete(fullfile(output_dir,'TremorCharacteristics_BAT.xlsx'))
writecell(tremor_char, fullfile(output_dir,'TremorCharacteristics_BAT.xlsx'))
fprintf('\n All done \n')