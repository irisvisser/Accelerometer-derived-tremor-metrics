%% Analyse tremor registration (RET project)
clear all, close all
addpath(genpath('/project/3011164.01/Iris'))
addpath('/home/common/matlab/fieldtrip')
ft_defaults()                                                       % Initialize FieldTrip
raw_dir         = '/project/3024005.03/raw';                        % Folder with Brainviion data
conf.output_dir = '/project/3011164.01/Iris';                       % Folder for output
ACC_channels    = 7:9;
cohort          = 'RET';

% Subjects
% Use data of sub-004 and sub-031 from MIND-PD 
subjects = 1:35;     
subjects = subjects(~ismember(subjects, [4 7 8 13 20 31 34 35])); % No clear postural tremor

% Load Castor data
clinical_data = readtable('/project/3011164.01/Iris/Castor/RET/The_Cerebral_Mechanisms_of_Re-em_export_20260407.csv');

%% Loop over subjects (posture)
tremor_char     = {'subject','cohort','diagnosis','group',...
    'age','sex','disease_duration','TRS_A','TRS_B','TRS_C','BFM_total','UPDRS_rest', 'UPDRS_postural','UPDRS_rigidity'...
    'log peak power','peak_freq','FWHM','TSI','HR','MHP_uncorr','MHP','CVIPI','SFR','SFR_peak_channel','ASI'};
fig_dir = '/project/3011164.01/Iris/Figures/RET/posture';           % Folder for saving figures
for sb = subjects
    sb_name = sprintf('sub-%03d',sb);

    %% Find data file
    conf.eegfile = pf_findfile([raw_dir '/sub-' sprintf('%03d',sb) '/ses-01/eeg'], '/Tremor_Registration_Run_1/&/.eeg/','fullfile');
    if sb == 1
        conf.eegfile = conf.eegfile(2);
    end

    %% Define trial
    cfg = [];
    if sb == 1
        cfg.dataset             = conf.eegfile{1};
    else
        cfg.dataset             = conf.eegfile;
    end
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Stimulus';
    cfg.trialdef.eventvalue = 'S 30';                       % Label of individual posture trial
    cfg.trialdef.prestim    = -35;                            % Trial starts 0s after marker
    cfg.trialdef.poststim   = 55;                           % Trial ends 20s after marker
    trialcfg                = ft_definetrial(cfg);
    
    % Select trial to analyse
    if sb == 1 || sb == 3 || sb == 27
        trialcfg.trl            = trialcfg.trl(3,:); 
    elseif sb == 15 || sb == 21 || sb == 23 || sb == 32 || sb == 33
        trialcfg.trl            = trialcfg.trl(2,:);            
    else
        trialcfg.trl            = trialcfg.trl(1,:); 
    end

    %% Clinical data
    diagnosis = 'PD'; group = 'PD';
    sub_index = find(strcmp(sb_name,clinical_data.ParticipantId));
    
    % MDS-UPDRS
    if strcmp(clinical_data.Registration_side(sub_index), 'Links')
        UPDRS_rest = clinical_data.MDS_UPDRS_resting_tremor_arm_left(sub_index);
        UPDRS_postural = clinical_data.MDS_UPDRS_postural_tremor_left(sub_index);
        UPDRS_rididity = clinical_data.MDS_UPDRS_rigidity_arm_left(sub_index);
    elseif strcmp(clinical_data.Registration_side(sub_index), 'Rechts')
        UPDRS_rest = clinical_data.MDS_UPDRS_resting_tremor_arm_right(sub_index);
        UPDRS_postural = clinical_data.MDS_UPDRS_postural_tremor_right(sub_index);
        UPDRS_rididity = clinical_data.MDS_UPDRS_rigidity_arm_right(sub_index);
    end

    % Sex
    if strcmp(clinical_data.Demografisch_geslacht(sub_index),'Man')
        sex = 1;
    elseif strcmp(clinical_data.Demografisch_geslacht(sub_index),'Vrouw')
        sex = 0;
    end
    demographics = {clinical_data.Demografisch_leeftijd(sub_index) sex round(clinical_data.Demografisch_ziekteduur_subjectief(sub_index)/12) 'NA' 'NA' 'NA' 'NA' UPDRS_rest UPDRS_postural UPDRS_rididity};

    tremor_char = CalculateTremorCharacteristics(trialcfg, ACC_channels,sb_name,diagnosis,cohort,demographics,tremor_char,fig_dir);
    fprintf(['\n subject ' sprintf('sub-%03d',sb) ' done \n'])

end
delete(fullfile(conf.output_dir,'TremorCharacteristics_RET_posture.xlsx'))
writecell(tremor_char, fullfile(conf.output_dir,'TremorCharacteristics_RET_posture.xlsx'))

%% Loop over subjects (rest)
tremor_char     = {'subject','cohort','diagnosis','group',...
    'age','sex','disease_duration','TRS_A','TRS_B','TRS_C','BFM_total','UPDRS_rest', 'UPDRS_postural','UPDRS_rigidity'...
    'log peak power','peak_freq','FWHM','TSI','HR','MHP_uncorr','MHP','CVIPI','SFR','SFR_peak_channel','ASI'};
fig_dir = '/project/3011164.01/Iris/Figures/RET/rest'; 

for sb = subjects
    sb_name = sprintf('sub-%03d',sb);

    %% Find data file
    conf.eegfile = pf_findfile([raw_dir '/sub-' sprintf('%03d',sb) '/ses-01/eeg'], '/Tremor_Registration_Run_1/&/.eeg/','fullfile');
    if sb == 1
        conf.eegfile = conf.eegfile(2);
    end

    %% Define trial
    cfg = [];
    if sb == 1
        cfg.dataset             = conf.eegfile{1};
    else
        cfg.dataset             = conf.eegfile;
    end
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Stimulus';
    cfg.trialdef.eventvalue = 'S 10';                       % Label of individual posture trial
    cfg.trialdef.prestim    = 0;       
    cfg.trialdef.poststim   = 20;                           % Trial ends 20s after marker
    trialcfg                = ft_definetrial(cfg);
    
    % Select trial to analyse
    if sb == 32 
        trialcfg.trl            = trialcfg.trl(3,:); 
    elseif sb == 5 || sb == 17 || sb == 23
        trialcfg.trl            = trialcfg.trl(2,:); 
    else
        trialcfg.trl            = trialcfg.trl(1,:); 
    end 

    %% Clinical data
    diagnosis = 'PD'; group = 'PD';
    sub_index = find(strcmp(sb_name,clinical_data.ParticipantId));
    
    % MDS-UPDRS
    if strcmp(clinical_data.Registration_side(sub_index), 'Links')
        UPDRS_rest = clinical_data.MDS_UPDRS_resting_tremor_arm_left(sub_index);
        UPDRS_postural = clinical_data.MDS_UPDRS_postural_tremor_left(sub_index);
        UPDRS_rididity = clinical_data.MDS_UPDRS_rigidity_arm_left(sub_index);
    elseif strcmp(clinical_data.Registration_side(sub_index), 'Rechts')
        UPDRS_rest = clinical_data.MDS_UPDRS_resting_tremor_arm_right(sub_index);
        UPDRS_postural = clinical_data.MDS_UPDRS_postural_tremor_right(sub_index);
        UPDRS_rididity = clinical_data.MDS_UPDRS_rigidity_arm_right(sub_index);
    end

    % Sex
    if strcmp(clinical_data.Demografisch_geslacht(sub_index),'Man')
        sex = 1;
    elseif strcmp(clinical_data.Demografisch_geslacht(sub_index),'Vrouw')
        sex = 0;
    end
    demographics = {clinical_data.Demografisch_leeftijd(sub_index) sex round(clinical_data.Demografisch_ziekteduur_subjectief(sub_index)/12) 'NA' 'NA' 'NA' 'NA' UPDRS_rest UPDRS_postural UPDRS_rididity};
    %demographics = {str2double(clinical_data.Demografisch_leeftijd(sub_index)) sex round(str2double(clinical_data.Demografisch_ziekteduur_subjectief(sub_index))/12) 'NA' 'NA' 'NA' 'NA'};

    tremor_char = CalculateTremorCharacteristics(trialcfg, ACC_channels,sb_name,diagnosis,cohort,demographics,tremor_char,fig_dir);
    fprintf(['\n subject ' sprintf('sub-%03d',sb) ' done \n'])

end
delete(fullfile(conf.output_dir,'TremorCharacteristics_RET_rest.xlsx'))
writecell(tremor_char, fullfile(conf.output_dir,'TremorCharacteristics_RET_rest.xlsx'))

%% Calculate maximum power over 60 sec trial
count = 1;
ratio = 9.81/1450000;
number_subjects                 = numel(subjects);
maximum_tremor_power_posture    = nan(number_subjects,1);
maximum_tremor_power_rest       = nan(number_subjects,1);
corr_power_posture              = nan(number_subjects,1);
corr_power_rest                 = nan(number_subjects,1);
fig_dir = '/project/3011164.01/Iris/Figures/RET/mtmconvol';
for sb = subjects
    sb_name = sprintf('sub-%03d',sb);

    % Find data file
    conf.eegfile = pf_findfile([raw_dir '/sub-' sprintf('%03d',sb) '/ses-01/eeg'], '/Tremor_Registration_Run_1/&/.eeg/','fullfile');
    if sb == 1
        conf.eegfile = conf.eegfile(2);
    end

    % --- POSTURE ---
    % Define trial
    cfg = [];
    if sb == 1
        cfg.dataset             = conf.eegfile{1};
    else
        cfg.dataset             = conf.eegfile;
    end
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Stimulus';
    cfg.trialdef.eventvalue = 'S 30';                       % Label of individual posture trial
    cfg.trialdef.prestim    = 0;       
    cfg.trialdef.poststim   = 60;                           % Trial ends 20s after marker
    trialcfg                = ft_definetrial(cfg);

    % Select trial to analyse
    if sb == 1 || sb == 3 || sb == 27
        trialcfg.trl            = trialcfg.trl(3,:); 
    elseif sb == 15 || sb == 21 || sb == 23 || sb == 32 || sb == 33
        trialcfg.trl            = trialcfg.trl(2,:);            
    else
        trialcfg.trl            = trialcfg.trl(1,:); 
    end
    trialcfg.channel        = ACC_channels;                    % ACC channels
    ACC_preproc             = ft_preprocessing(trialcfg);
    ACC_preproc.trial{1} = ACC_preproc.trial{1}*ratio;
    
    cfg = [];
    cfg.output              = 'pow';                                % Compute power spectrum
    cfg.method              = 'mtmconvol';                          % Sliding window time-frequency analysis
    cfg.foi                 = 0.5:0.2:20;                           % Frequencies of interest (0.5–16 Hz, in 0.2 Hz steps)
    cfg.t_ftimwin           = repmat(5,1,length(cfg.foi));          % Time window
    cfg.toi                 = 'all';                                % Time points 
    cfg.taper               = 'hanning';                            % Hanning taper
    cfg.keeptrials          = 'no';
    TFR                     = ft_freqanalysis(cfg, ACC_preproc);
    TFR_sum = TFR;
    TFR_sum.powspctrm = squeeze(sum(TFR.powspctrm,1));              % Sum over 3 axes
    PSD.powspctrm = sum(TFR_sum.powspctrm,2,"omitnan");             % Sum over timepoints

    % Calculate peak frequency
    if strcmp(sb_name,'sub-121') & strcmp(cohort,'MINDPD')
        idx_freq_range = find(TFR.freq >= 2.5 & TFR.freq <= 10);            % Define frequencies of interest
    else
        idx_freq_range = find(TFR.freq >= 3 & TFR.freq <= 10);              % Define frequencies of interest
    end
    [peak_power, idx_peak_freq_range] = max(PSD.powspctrm(idx_freq_range)); % Peak power and its index within frequency range
    idx_peak_freq = idx_freq_range(idx_peak_freq_range);                    % Convert local index to global index in PSD.freq
    peak_freq = TFR.freq(idx_peak_freq);                                    % Get actual peak frequency value (Hz)
    tremor_power = log10(TFR_sum.powspctrm(idx_peak_freq,:));               % Power at peak frequency
    maximum_tremor_power_posture(count) = prctile(tremor_power,90);            % 90th percentile tremor power as maximal tremor
 
    % Calculate power over time at first higher harmonic
    second_harmonic_estimation = 2 * peak_freq;                                         % Estimate frequency of second harmonic [Hz]
    second_harmonic_range = find(TFR.freq >= second_harmonic_estimation - 1 ...     % Find frequency indices within +- 1 Hz range of estimated second harmonic
    & TFR.freq <= second_harmonic_estimation + 1);
    [second_harmonic_power,second_harmonic_idx] = max(PSD.powspctrm(second_harmonic_range)); % Find maximum power within range
    second_harmonic_idx = second_harmonic_range(second_harmonic_idx);  
    harmonic_freq = TFR.freq(second_harmonic_idx);  
    harmonic_power = log10(TFR_sum.powspctrm(second_harmonic_idx,:));               % Power at peak frequency

    figure, hold on,
    plot(TFR.freq,PSD.powspctrm)
    scatter(peak_freq,peak_power,'filled')
    scatter(harmonic_freq,second_harmonic_power,'filled')
    title(sb_name)
    filename = [sb_name '_PSD_mtmconvol_posture'];
    saveas(gcf, fullfile(fig_dir, filename),'png');
    close(gcf)

    % Correlation between peak power and first higher harmonic power
    corr_power_posture(count) = corr(tremor_power(:),harmonic_power(:),'Type', 'Spearman','Rows', 'complete');

    % --- REST ---
    % Define trial
    cfg = [];
    if sb == 1
        cfg.dataset             = conf.eegfile{1};
    else
        cfg.dataset             = conf.eegfile;
    end
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Stimulus';
    cfg.trialdef.eventvalue = 'S 10';                       % Label of individual posture trial
    cfg.trialdef.prestim    = 0;       
    cfg.trialdef.poststim   = 60;                           % Trial ends 20s after marker
    trialcfg                = ft_definetrial(cfg);

    % Select trial to analyse
    if sb == 32 
        trialcfg.trl            = trialcfg.trl(3,:); 
    elseif sb == 5 || sb == 17 || sb == 23
        trialcfg.trl            = trialcfg.trl(2,:); 
    else
        trialcfg.trl            = trialcfg.trl(1,:); 
    end 
    trialcfg.channel     = ACC_channels;                    % ACC channels
    ACC_preproc          = ft_preprocessing(trialcfg);
    ACC_preproc.trial{1} = ACC_preproc.trial{1}*ratio;

    cfg = [];
    cfg.output              = 'pow';                                % Compute power spectrum
    cfg.method              = 'mtmconvol';                          % Sliding window time-frequency analysis
    cfg.foi                 = 0.5:0.2:20;                           % Frequencies of interest (0.5–16 Hz, in 0.2 Hz steps)
    cfg.t_ftimwin           = repmat(5,1,length(cfg.foi));          % Time window
    cfg.toi                 = 'all';                                % Time points 
    cfg.taper               = 'hanning';                            % Hanning taper
    cfg.keeptrials          = 'no';
    TFR                     = ft_freqanalysis(cfg, ACC_preproc);
    TFR_sum = TFR;
    TFR_sum.powspctrm = squeeze(sum(TFR.powspctrm,1));              % Sum over 3 axes
    PSD.powspctrm = sum(TFR_sum.powspctrm,2,"omitnan");             % Sum over timepoints

    % Calculate peak frequency
    if strcmp(sb_name,'sub-121') & strcmp(cohort,'MINDPD')
        idx_freq_range = find(TFR.freq >= 2.5 & TFR.freq <= 10);            % Define frequencies of interest
    else
        idx_freq_range = find(TFR.freq >= 3 & TFR.freq <= 10);              % Define frequencies of interest
    end
    [peak_power, idx_peak_freq_range] = max(PSD.powspctrm(idx_freq_range)); % Peak power and its index within frequency range
    idx_peak_freq = idx_freq_range(idx_peak_freq_range);                    % Convert local index to global index in PSD.freq
    peak_freq = TFR.freq(idx_peak_freq);                                    % Get actual peak frequency value (Hz)
    tremor_power = log10(TFR_sum.powspctrm(idx_peak_freq,:));               % Power at peak frequency
    maximum_tremor_power_rest(count) = prctile(tremor_power,90);            % 90th percentile tremor power as maximal tremor

    % Calculate power over time at first higher harmonic
    second_harmonic_estimation = 2 * peak_freq;                                         % Estimate frequency of second harmonic [Hz]
    second_harmonic_range = find(TFR.freq >= second_harmonic_estimation - 1 ...     % Find frequency indices within +- 1 Hz range of estimated second harmonic
    & TFR.freq <= second_harmonic_estimation + 1);
    [second_harmonic_power,second_harmonic_idx] = max(PSD.powspctrm(second_harmonic_range)); % Find maximum power within range
    second_harmonic_idx = second_harmonic_range(second_harmonic_idx);  
    harmonic_freq = TFR.freq(second_harmonic_idx);  
    harmonic_power = log10(TFR_sum.powspctrm(second_harmonic_idx,:));               % Power at peak frequency
    
    figure, hold on,
    plot(TFR.freq,PSD.powspctrm)
    scatter(peak_freq,peak_power,'filled')
    scatter(harmonic_freq,second_harmonic_power,'filled')
    title(sb_name)
    filename = [sb_name '_PSD_mtmconvol_rest'];
    saveas(gcf, fullfile(fig_dir, filename),'png');
    close(gcf)

    % Correlation between peak power and first higher harmonic power
    corr_power_rest(count) = corr(tremor_power(:),harmonic_power(:),'Type', 'Spearman','Rows', 'complete');
    count = count + 1;
end

% maximum_tremor = [subjects; maximum_tremor_power_posture; maximum_tremor_power_rest];
% delete(fullfile(conf.output_dir,'maximum_tremor_RET.xlsx'))
% writematrix(maximum_tremor, fullfile(conf.output_dir,'maximum_tremor_RET.xlsx'))

Table_rest = readtable('/project/3011164.01/Iris/TremorCharacteristics_RET_rest.xlsx');
Table_posture = readtable('/project/3011164.01/Iris/TremorCharacteristics_RET_posture.xlsx');
Table_posture.max_tremor_power = maximum_tremor_power_posture;
Table_posture.corr_power = corr_power_posture;
Table_rest.max_tremor_power = maximum_tremor_power_rest;
Table_rest.corr_power = corr_power_rest;
delete(fullfile(conf.output_dir,'TremorCharacteristics_RET_posture_extra.xlsx'))
writetable(Table_posture, fullfile(conf.output_dir,'TremorCharacteristics_RET_posture_extra.xlsx'))
delete(fullfile(conf.output_dir,'TremorCharacteristics_RET_rest_extra.xlsx'))
writetable(Table_rest, fullfile(conf.output_dir,'TremorCharacteristics_RET_rest_extra.xlsx'))