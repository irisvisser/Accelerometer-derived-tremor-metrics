%% Analyse tremor registration (project 3011164.01)
clear all, close all
addpath(genpath('/project/3011164.01/Iris'))
addpath('/home/common/matlab/fieldtrip')
ft_defaults()                                                       % Initialize Fieldtrip
raw_dir         = '/project/3011164.01/raw/Brainvision';            % Folder with Brainvision data
fig_dir         = '/project/3011164.01/Iris/Figures/Donders';       % Folder for saving figures
conf.output_dir = '/project/3011164.01/Iris';                       % Folder for output

% Subjects
subjects = {'D02'; 'D03'; 'D04'; 'D05'; 'D06'; 'E08'; 'D10'; 'E13'; 'E15'; 'E16'; ...
    'E17'; 'D18'; 'E20'; 'D21'; 'E23'; 'D24'; 'D26'; 'D27'; 'E28'; 'E29'; ...
    'E30'; 'D31'; 'E32'; 'E34'; 'D37'; 'D39'; 'D40'; 'E41'; 'D42'};
% E22 and E38 did not have tremor as seen from PSD and spectograms

cohort = 'Donders';
tremor_char     = {'subject','cohort','diagnosis','group',...
    'age','sex','disease_duration','TRS_A','TRS_B','TRS_C','BFM_total','UPDRS_rest', 'UPDRS_postural','UPDRS_rigidity'...
    'log peak power','peak_freq','FWHM','TSI','HR','MHP_uncorr','MHP','CVIPI','SFR','SFR_peak_channel','ASI'};
visual_check_TFR = 'no';                                            % Check data visually (yes/no)

% Load clinical data
clinical_data = readtable('/project/3011164.01/Iris/Castor/Donders/The_cerebral_mechanisms_underlyi_export_20211117.csv');

%% Loop over subjects
for sb = 1:length(subjects)
    sb_name = subjects{sb};

    %% Find data file
    if  strcmp(subjects{sb},'E38')
        conf.eegfile = pf_findfile(raw_dir,['/' subjects{sb} '/&/tremorregistratie/&/.eeg/'],'fullfile');
    else
        conf.eegfile = pf_findfile(raw_dir,['/' subjects{sb} '/&/tremorregistration/&/.eeg/'],'fullfile');
    end

    %% Define ACC channels
    if strcmp(subjects{sb},'D03') || strcmp(subjects{sb},'D21') || strcmp(subjects{sb},'E32') || strcmp(subjects{sb},'E36') || strcmp(subjects{sb},'D37') || strcmp(subjects{sb},'E38') || strcmp(subjects{sb},'D42')
        ACC_channels = 7:9;
    elseif strcmp(subjects{sb},'D26') || strcmp(subjects{sb},'E28') || strcmp(subjects{sb},'E34')
        ACC_channels = 9:11;
    else
        ACC_channels = 6:8;
    end

    %% Define trial
    % Subject D03 accidentally has 2 eeg files
    cfg = [];
    if strcmp(subjects{sb},'D03')
        cfg.dataset                 = conf.eegfile{1};
    else
        cfg.dataset                 = conf.eegfile;
    end
    cfg.trialfun                    = 'ft_trialfun_general';        % Default function
    cfg.trialdef.eventtype          = 'Comment';
    if strcmp(subjects{sb},'D03')
        cfg.trialdef.eventvalue     = 'start_posture';
    elseif strcmp(subjects{sb},'D10') || strcmp(subjects{sb},'D21')
        cfg.trialdef.eventvalue     = 'start_individualposture';
    elseif strcmp(subjects{sb},'E23') ||  strcmp(subjects{sb},'E38')  || strcmp(subjects{sb},'D40') ...
            || strcmp(subjects{sb},'E16') || strcmp(subjects{sb},'D31') % No tremor in individual posture
        cfg.trialdef.eventvalue     = 'start_posturestandardized';
    else
        cfg.trialdef.eventvalue     = 'start_postureindividual';
    end
    cfg.trialdef.prestim            = -2;                            % Trial starts 0s after marker
    cfg.trialdef.poststim           = 22;                           % Trial ends 20s after marker
    trialcfg                        = ft_definetrial(cfg);

    % D03 has 2 start_posture trials, use only the second (wingbeating) trial
    if strcmp(subjects{sb},'D03')
        trialcfg.trl = trialcfg.trl(2,:);
    end

    %% Clinical data
    % Diagnosis (see 3011164.01/Iris/3011164.01_Castor_detailedclinicaldata_IV.xlsx)
    if strcmp(subjects{sb},'E22') || strcmp(subjects{sb},'E23') || strcmp(subjects{sb},'E29') || strcmp(subjects{sb},'E30') || strcmp(subjects{sb},'E41')
        diagnosis =  'ET'; group = ' ETS';
    elseif strcmp(subjects{sb},'D02') || strcmp(subjects{sb},'D03') || strcmp(subjects{sb},'E15') || strcmp(subjects{sb},'D18') || strcmp(subjects{sb},'D26')
        diagnosis = 'TAWD'; group = ' DTS';
    else
        diagnosis = 'DT'; group = ' DTS';
    end

    sub_index = find(strcmp(subjects{sb},clinical_data.info_general_SubjectID));
    demographics = {clinical_data.info_general_age(sub_index) (2-clinical_data.info_general_gender(sub_index)) (clinical_data.info_general_age(sub_index)-clinical_data.info_general_agediseaseonset(sub_index)) ...
        clinical_data.clinicaltest_TRSpartA(sub_index) clinical_data.clinicaltest_TRSpartB(sub_index) clinical_data.clinicaltest_TRSpartC(sub_index) clinical_data.clinicaltest_BFM(sub_index) 'NA' 'NA' 'NA'};

    %% Calculate tremor characteristics  
    tremor_char = CalculateTremorCharacteristics(trialcfg, ACC_channels,sb_name,diagnosis,cohort,demographics,tremor_char,fig_dir);
    fprintf(['\n subject ' subjects{sb} ' done \n'])
end

delete(fullfile(conf.output_dir,'TremorCharacteristics_Donders.xlsx'))
writecell(tremor_char, fullfile(conf.output_dir,'TremorCharacteristics_Donders.xlsx'))