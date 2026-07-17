%% Analyse tremor registration (MINDPD project)
clear all, close all
addpath(genpath('/project/3011164.01/Iris'))
addpath('/home/common/matlab/fieldtrip')
ft_defaults()                                                       % Initialize FieldTrip
raw_dir         = '/project/3024016.01/raw';                        % Folder with Brainviion data
conf.output_dir = '/project/3011164.01/Iris';                       % Folder for output
ACC_channels    = 1:3;
cohort          = 'MINDPD';

%% Select participants with postural tremor (UPDRS postural tremor >= 2)
Castor_data = readtable('/project/3011164.01/Iris/Castor/MINDPD/The_effect_of_MBCT_on_psychologi_export_20260320');
subs = 1:124;
postural_tremor_score = zeros(length(subs),1);

for i = subs
    idx = find(Castor_data.subjectID_confirm == i);
    if Castor_data.TREM_hand_acc(idx) == 1 % Left
        postural_tremor_score(i) = Castor_data.Up3OfPosTL_1(idx);
    elseif Castor_data.TREM_hand_acc(idx) == 2 % Right
        postural_tremor_score(i) = Castor_data.Up3OfPosTR_1(idx);
    end
end
postural_tremor_idx = subs(postural_tremor_score >= 2);

rows = ismember(Castor_data.subjectID_confirm, postural_tremor_idx);
incl_subs_demog = Castor_data(rows,{'ParticipantId','subjectID_confirm','INFO_age_cont', 'INFO_gender','SCR_PDduration',...
    'TREM_hand_acc','TREM_comments_tremorreg2','Up3OfPosTL_1','Up3OfPosTR_1','Up3OfRAmpArmL_1','Up3OfRAmpArmR_1','Up3OfRigLue_1', 'Up3OfRigRue_1'});
incl_subs_demog.INFO_gender = (incl_subs_demog.INFO_gender == 1);
%incl_subs_demog.postural_tremor = max(incl_subs_demog.Up3OfPosTL_1,incl_subs_demog.Up3OfPosTR_1);
incl_subs_demog(ismember(incl_subs_demog.subjectID_confirm, [83 105]), :) = []; % No tremor
incl_subs = incl_subs_demog.subjectID_confirm';
incl_subs = incl_subs(~ismember(incl_subs, [18 56])); % sub-18: Use RET-data (more tremor from acc-signal), sub-56: no tremor on video

%% Loop over subjects (posture)
tremor_char     = {'subject','cohort','diagnosis','group',...
    'age','sex','disease_duration','TRS_A','TRS_B','TRS_C','BFM_total','UPDRS_rest', 'UPDRS_postural','UPDRS_rigidity'...
    'log peak power','peak_freq','FWHM','TSI','HR','MHP_uncorr','MHP','CVIPI','SFR','SFR_peak_channel','ASI'};
fig_dir = '/project/3011164.01/Iris/Figures/MINDPD/posture'; % Folder for saving figures
for sb = incl_subs
    sb_name = sprintf('sub-%03d',sb);

    %% Find data file
    conf.eegfile = pf_findfile([raw_dir '/sub-' sprintf('%03d',sb) '/ses-T0/eeg'], '/*tremorregis/&/.eeg/','fullfile');

    %% Define trial
    cfg = [];
    cfg.dataset             = conf.eegfile;
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Comment';
    cfg.trialdef.eventvalue = 'posture';                    % Label of individual posture trial
    cfg.trialdef.prestim    = -35;                          % Trial starts 0s after marker
    cfg.trialdef.poststim   = 55;                           % Trial ends 20s after marker 
    trialcfg                = ft_definetrial(cfg);   
    if sb == 29 || sb == 63
        trialcfg.trl            = trialcfg.trl(2,:); 
    else
        trialcfg.trl            = trialcfg.trl(1,:); 
    end 

    %% Clinical data
    diagnosis = 'PD'; group = 'PD';
    idx = ismember(incl_subs_demog.subjectID_confirm,sb);
    if incl_subs_demog.TREM_hand_acc(idx) == 1 % Left
        UPDRS_rest = incl_subs_demog.Up3OfRAmpArmL_1(idx);
        UPDRS_postural = incl_subs_demog.Up3OfPosTL_1(idx);
        UPDRS_rigidity = incl_subs_demog.Up3OfRigLue_1(idx);
    elseif incl_subs_demog.TREM_hand_acc(idx) == 2 % Right
        UPDRS_rest = incl_subs_demog.Up3OfRAmpArmR_1(idx);
        UPDRS_postural = incl_subs_demog.Up3OfPosTR_1(idx);
        UPDRS_rigidity = incl_subs_demog.Up3OfRigRue_1(idx);
    end 
    demographics = {incl_subs_demog.INFO_age_cont(idx) incl_subs_demog.INFO_gender(idx) incl_subs_demog.SCR_PDduration(idx) 'NA' 'NA' 'NA' 'NA' UPDRS_rest UPDRS_postural UPDRS_rigidity};
    tremor_char = CalculateTremorCharacteristics(trialcfg, ACC_channels,sb_name,diagnosis,cohort,demographics,tremor_char,fig_dir);
    fprintf(['\n subject ' sprintf('sub-%03d',sb) ' done \n'])
end
delete(fullfile(conf.output_dir,'TremorCharacteristics_MINDPD_posture.xlsx'))
writecell(tremor_char, fullfile(conf.output_dir,'TremorCharacteristics_MINDPD_posture.xlsx'))

%% Loop over subjects (rest)
tremor_char     = {'subject','cohort','diagnosis','group',...
    'age','sex','disease_duration','TRS_A','TRS_B','TRS_C','BFM_total','UPDRS_rest', 'UPDRS_postural','UPDRS_rigidity'...
    'log peak power','peak_freq','FWHM','TSI','HR','MHP_uncorr','MHP','CVIPI','SFR','SFR_peak_channel','ASI'};
fig_dir = '/project/3011164.01/Iris/Figures/MINDPD/rest';
for sb = incl_subs
    sb_name = sprintf('sub-%03d',sb);

    %% Find data file
    conf.eegfile = pf_findfile([raw_dir '/sub-' sprintf('%03d',sb) '/ses-T0/eeg'], '/*tremorregis/&/.eeg/','fullfile');

    %% Define trial
    cfg = [];
    cfg.dataset             = conf.eegfile;
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Comment';
    cfg.trialdef.eventvalue = 'rest';                    % Label of individual posture trial
    cfg.trialdef.prestim    = 0;                          % Trial starts 0s after marker
    cfg.trialdef.poststim   = 20;                           % Trial ends 20s after marker    
    trialcfg                = ft_definetrial(cfg);
    if sb == 29 || sb == 63
        trialcfg.trl            = trialcfg.trl(2,:); 
    else
        trialcfg.trl            = trialcfg.trl(1,:); 
    end 

    %% Clinical data
    diagnosis = 'PD'; group = 'PD';
    idx = ismember(incl_subs_demog.subjectID_confirm,sb);
    if incl_subs_demog.TREM_hand_acc(idx) == 1 % Left
        UPDRS_rest = incl_subs_demog.Up3OfRAmpArmL_1(idx);
        UPDRS_postural = incl_subs_demog.Up3OfPosTL_1(idx);
        UPDRS_rigidity = incl_subs_demog.Up3OfRigLue_1(idx);
    elseif incl_subs_demog.TREM_hand_acc(idx) == 2 % Right
        UPDRS_rest = incl_subs_demog.Up3OfRAmpArmR_1(idx);
        UPDRS_postural = incl_subs_demog.Up3OfPosTR_1(idx);
        UPDRS_rigidity = incl_subs_demog.Up3OfRigRue_1(idx);
    end 
    demographics = {incl_subs_demog.INFO_age_cont(idx) incl_subs_demog.INFO_gender(idx) incl_subs_demog.SCR_PDduration(idx) 'NA' 'NA' 'NA' 'NA' UPDRS_rest UPDRS_postural UPDRS_rigidity};
    tremor_char = CalculateTremorCharacteristics(trialcfg, ACC_channels,sb_name,diagnosis,cohort,demographics,tremor_char,fig_dir);
    fprintf(['\n subject ' sprintf('sub-%03d',sb) ' done \n'])
end
delete(fullfile(conf.output_dir,'TremorCharacteristics_MINDPD_rest.xlsx'))
writecell(tremor_char, fullfile(conf.output_dir,'TremorCharacteristics_MINDPD_rest.xlsx'))

%% Calculate maximum power over 60 sec trial
count = 1;
ratio = 9.81/1450000;
number_subjects                 = numel(incl_subs);
maximum_tremor_power_posture    = nan(number_subjects,1);
maximum_tremor_power_rest       = nan(number_subjects,1);
corr_power_posture              = nan(number_subjects,1);
corr_power_rest                 = nan(number_subjects,1);
fig_dir = '/project/3011164.01/Iris/Figures/MINDPD/mtmconvol';

for sb = incl_subs
    sb_name = sprintf('sub-%03d',sb);
    conf.eegfile = pf_findfile([raw_dir '/sub-' sprintf('%03d',sb) '/ses-T0/eeg'], '/*tremorregis/&/.eeg/','fullfile');

    % --- POSTURE ---
    % Define trial
    cfg = [];
    cfg.dataset             = conf.eegfile;
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Comment';
    cfg.trialdef.eventvalue = 'posture';                       % Label of individual posture trial
    cfg.trialdef.prestim    = 0;       
    cfg.trialdef.poststim   = 60;                           % Trial ends 20s after marker
    trialcfg                = ft_definetrial(cfg);

    % Select trial to analyse
    if sb == 29 || sb == 63
        trialcfg.trl            = trialcfg.trl(2,:); 
    else
        trialcfg.trl            = trialcfg.trl(1,:); 
    end 
    trialcfg.channel        = ACC_channels;                    % ACC channels
    ACC_preproc             = ft_preprocessing(trialcfg);
    ACC_preproc.trial{1}    = ACC_preproc.trial{1}*ratio;
    
    % Calculate PSD and TFR
    cfg = [];
    cfg.output              = 'pow';                                % Compute power spectrum
    cfg.method              = 'mtmconvol';                          % Sliding window time-frequency analysis
    cfg.foi                 = 0.5:0.2:20;                           % Frequencies of interest (0.5–16 Hz, in 0.2 Hz steps)
    cfg.t_ftimwin           = repmat(5,1,length(cfg.foi));          % Time window
    cfg.toi                 = 'all';                                % Time points 
    cfg.taper               = 'hanning';                            % Hanning taper
    cfg.keeptrials          = 'no';
    TFR                     = ft_freqanalysis(cfg, ACC_preproc);
    TFR_sum                 = TFR;
    TFR_sum.powspctrm       = squeeze(sum(TFR.powspctrm,1));        % Sum over 3 axes
    PSD.powspctrm           = sum(TFR_sum.powspctrm,2,"omitnan");   % Sum over timepoints
    
    % Calculate tremor power over time at peak frequency
    if strcmp(sb_name,'sub-121') 
        idx_freq_range = find(TFR.freq >= 2.5 & TFR.freq <= 10);            % Define frequencies of interest
    else
        idx_freq_range = find(TFR.freq >= 3 & TFR.freq <= 10);              % Define frequencies of interest
    end
    [peak_power, idx_peak_freq_range] = max(PSD.powspctrm(idx_freq_range)); % Peak power and its index within frequency range
    idx_peak_freq = idx_freq_range(idx_peak_freq_range);                    % Convert local index to global index in PSD.freq
    peak_freq = TFR.freq(idx_peak_freq);                                    % Get actual peak frequency value (Hz)
    tremor_power = log10(TFR_sum.powspctrm(idx_peak_freq,:));               % Power at peak frequency
    maximum_tremor_power_posture(count) = prctile(tremor_power,90);         % 90th percentile tremor power as maximal tremor
 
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
    cfg.dataset             = conf.eegfile;
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Comment';
    cfg.trialdef.eventvalue = 'rest';                       % Label of individual posture trial
    cfg.trialdef.prestim    = 0;       
    cfg.trialdef.poststim   = 60;                           % Trial ends 20s after marker
    trialcfg                = ft_definetrial(cfg);
    
    % Select trial to analyse
    if sb == 29 || sb == 63
        trialcfg.trl            = trialcfg.trl(2,:); 
    else
        trialcfg.trl            = trialcfg.trl(1,:); 
    end 
    trialcfg.channel     = ACC_channels;                    % ACC channels
    ACC_preproc          = ft_preprocessing(trialcfg);
    ACC_preproc.trial{1} = ACC_preproc.trial{1}*ratio;
    
    % Calculate PSD and TFR
    cfg                     = [];
    cfg.output              = 'pow';                                % Compute power spectrum
    cfg.method              = 'mtmconvol';                          % Sliding window time-frequency analysis
    cfg.foi                 = 0.5:0.2:20;                           % Frequencies of interest (0.5–16 Hz, in 0.2 Hz steps)
    cfg.t_ftimwin           = repmat(5,1,length(cfg.foi));          % Time window
    cfg.toi                 = 'all';                                % Time points 
    cfg.taper               = 'hanning';                            % Hanning taper
    cfg.keeptrials          = 'no';
    TFR                     = ft_freqanalysis(cfg, ACC_preproc);
    TFR_sum                 = TFR;
    TFR_sum.powspctrm       = squeeze(sum(TFR.powspctrm,1));        % Sum over 3 axes
    PSD.powspctrm           = sum(TFR_sum.powspctrm,2,"omitnan");   % Sum over timepoints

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

Table_rest = readtable('/project/3011164.01/Iris/TremorCharacteristics_MINDPD_rest.xlsx');
Table_posture = readtable('/project/3011164.01/Iris/TremorCharacteristics_MINDPD_posture.xlsx');
Table_posture.max_tremor_power = maximum_tremor_power_posture;
Table_posture.corr_power = corr_power_posture;
Table_rest.max_tremor_power = maximum_tremor_power_rest;
Table_rest.corr_power = corr_power_rest;
delete(fullfile(conf.output_dir,'TremorCharacteristics_MINDPD_posture_extra.xlsx'))
writetable(Table_posture, fullfile(conf.output_dir,'TremorCharacteristics_MINDPD_posture_extra.xlsx'))
delete(fullfile(conf.output_dir,'TremorCharacteristics_MINDPD_rest_extra.xlsx'))
writetable(Table_rest, fullfile(conf.output_dir,'TremorCharacteristics_MINDPD_rest_extra.xlsx'))