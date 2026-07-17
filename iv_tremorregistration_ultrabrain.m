%% Analyse tremor registration (Ultrabrain project)
clear all, close all
addpath(genpath('/project/3011164.01/Iris'))
addpath('/home/common/matlab/fieldtrip')
ft_defaults()                                                       % Initialize FieldTrip
raw_dir         = '/project/3011164.01/ULTRABRAIN/raw';             % Folder with Brainviion data
fig_dir         = '/project/3011164.01/Iris/Figures/Ultrabrain';    % Folder for saving figures
conf.output_dir = '/project/3011164.01/Iris';                       % Folder for output
cohort          = 'Paris';
tremor_char     = {'subject','cohort','diagnosis','group',...
    'age','sex','disease_duration','TRS_A','TRS_B','TRS_C','BFM_total','UPDRS_rest', 'UPDRS_postural','UPDRS_rigidity'...
    'log peak power','peak_freq','FWHM','TSI','HR','MHP_uncorr','MHP','CVIPI','SFR','SFR_peak_channel','ASI'};
visual_check_TFR = 'no';                                            % Check data visually (yes/no)

% Subjects
subjects = {'UB002'; 'UB003'; 'UB004';'UB005';'UB006';...
    'UB007'; 'UB009'; 'UB010'; 'UB011'; 'UB012';...
    'UB013'; 'UB014'; 'UB015'; 'UB016'; 'UB017'};                   % UB008 was excluded after first visit

% Load clinical data
clinical_data = readtable('/project/3011164.01/Iris/Castor/ULTRABRAIN/Raw data CRST.xlsx','Sheet',2);
demographic_data = readtable('/project/3011164.01/Iris/Castor/ULTRABRAIN/ClasseurIris_Ultrabrain.xlsx');

%% Loop over subjects
for sb = 1:length(subjects)
    sb_name = subjects{sb};

    %% Find data file
    if strcmp(subjects{sb},'UB002')
        conf.eegfile = pf_findfile([raw_dir '/sub-' subjects{sb} '/V1'], '/postureOutsideMRI/&/.eeg/','fullfile');
    else
        conf.eegfile = pf_findfile([raw_dir '/sub-' subjects{sb} '/V1'], '/tremor_registration/&/.eeg/','fullfile');
    end

    %% Define ACC channels
    if strcmp(subjects{sb},'UB002') || strcmp(subjects{sb},'UB003') || ... % One acc on treated side
            strcmp(subjects{sb},'UB005') || strcmp(subjects{sb},'UB007') || strcmp(subjects{sb},'UB013') || strcmp(subjects{sb},'UB014') || strcmp(subjects{sb},'UB016')  % Higher TRS posture left side
        ACC_channels = 9:11;
    else
        ACC_channels = 12:14; % Take right side if TRS posture left = right
    end

    %% Define trial
    cfg = [];
    cfg.dataset             = conf.eegfile;
    cfg.trialfun            = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype  = 'Comment'; 
    if strcmp(subjects{sb},'UB010')
        cfg.trialdef.eventvalue = 'start_standardposture';
    else
        cfg.trialdef.eventvalue = 'start_indivposture';         % Label of individual posture trial
    end 
    if strcmp(subjects{sb},'UB002')
        cfg.trialdef.prestim    = -32;                            % Trial starts 32s after marker (no tremor between 15 and 30 sec)
        cfg.trialdef.poststim   = 52;  
    else
        cfg.trialdef.prestim    = -2;                            % Trial starts 2s after marker
        cfg.trialdef.poststim   = 22;                           % Trial ends 20s after marker
    end 
    trialcfg                = ft_definetrial(cfg);

    % Keep only first start_indivposture trial for UB-006
    if strcmp(subjects{sb},'UB006')
        trialcfg.trl = trialcfg.trl(1,:);
    end
   
    %% Clinical data
    diagnosis = 'ET'; group = 'ETS';
    sub_index = find(strcmp(sb_name,clinical_data.Var1));
    sub_index2 = find(strcmp(sb_name,demographic_data.Var1));
    if strcmp(demographic_data.Sex(sub_index2),'Male')
        sex = 1;
    elseif strcmp(demographic_data.Sex(sub_index2),'Female')
        sex = 0;
    end
    demographics = {demographic_data.Age_years_(sub_index2) sex demographic_data.DiseaseDuration_years_(sub_index2) ...
        clinical_data.TotalPartA(sub_index) clinical_data.TotalPartB(sub_index) clinical_data.TotalPartC(sub_index) 'NA' 'NA' 'NA' 'NA'};

    %% Calculate tremor characteristics
    tremor_char = CalculateTremorCharacteristics(trialcfg,ACC_channels,sb_name,diagnosis,cohort,demographics,tremor_char,fig_dir);
    fprintf(['\n subject ' subjects{sb} ' done \n'])
end

delete(fullfile(conf.output_dir,'TremorCharacteristics_Paris.xlsx'))
writecell(tremor_char, fullfile(conf.output_dir,'TremorCharacteristics_Paris.xlsx'))
fprintf('\n All done \n')