%% ============================================================
% Extract trialwise alpha phase, alpha power and N1 amplitude
% for AV200 trials
%
% Epoch:
%   -0.900 to 0.800 s
%   auditory onset = 0
%   visual onset   = -0.200 s
%
% trialinfo:
%   1 = 200C
%   2 = 200I
%   3 = 300C
%   4 = 300I
%   5 = 600C
%   6 = 600I
%
% Main question:
%   Does momentary alpha state modulate the N1 congruency effect?
%% ============================================================

clear;
clc;

%% ------------------------------------------------------------
% 1. Select input files
%% ------------------------------------------------------------

[filelist, filepath] = uigetfile( ...
    {'*.mat', 'FieldTrip files (*.mat)'}, ...
    'Select FieldTrip files', ...
    'MultiSelect', 'on');

if isequal(filelist, 0)
    error('No files selected.');
end

if ischar(filelist)
    filelist = {filelist};
end

%% ------------------------------------------------------------
% 2. Output folder
%% ------------------------------------------------------------

save_dir = fullfile(filepath, 'AV200_alpha_state_results');

if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

%% ------------------------------------------------------------
% 3. Analysis settings
%% ------------------------------------------------------------

% Fixed alpha range
alpha_band = [8 12];

% Visual ROI
visual_ROI_requested = { ...
    'O1', 'Oz', 'O2'};

% Frontotemporal / auditory-related ROI
auditory_ROI_requested = { ...
     'FC1','FC2', ...
    'C3','C4', 'Cz'};

% N1 ROI based on previous ERP analysis
n1_ROI_requested = { ...
     'Cz'};

% AV200 timing
visual_onset   = -0.200;
auditory_onset =  0.000;

%% Primary phase points
%
% Previsual phase:
%   50 ms before visual-letter onset.
%
% Postvisual / pre-auditory phase:
%   -0.100 s is the midpoint between visual onset (-0.200 s)
%   and auditory onset (0 s). It is therefore 100 ms after the
%   visual letter and 100 ms before the speech sound.
%
% The group-level AV200 LME can additionally use a short circular
% phase window centred on this point, e.g. [-0.120 -0.080] s.

phase_previsual_time   = -0.250;
phase_preauditory_time = -0.100;

%% Power windows

% Previsual visual state:
% 200 to 50 ms before visual onset.
power_previsual_visual_win = [-0.400 -0.250];

% Postvisual visual state:
% 50 to 150 ms after visual onset, ending 50 ms before sound.
power_postvisual_visual_win = [-0.120 -0.060];

% Pre-auditory frontotemporal state:
% the same interstimulus interval as the postvisual visual window.
power_preauditory_auditory_win = [-0.120 -0.060];

%% N1 window
n1_win = [0.100 0.130];

%% ------------------------------------------------------------
% 4. Process participants
%% ------------------------------------------------------------

for s = 1:numel(filelist)

    filename = filelist{s};
    [~, subject_name, ~] = fileparts(filename);

    fprintf('\n====================================================\n');
    fprintf('[%d/%d] Processing %s\n', ...
        s, numel(filelist), filename);
    fprintf('====================================================\n');

    %% --------------------------------------------------------
    % Load FieldTrip data
    %% --------------------------------------------------------

    loaded = load(fullfile(filepath, filename));

    if isfield(loaded, 'data_ft')
        data = loaded.data_ft;

    elseif isfield(loaded, 'data_input')
        data = loaded.data_input;

    else
        variables = fieldnames(loaded);

        if numel(variables) == 1
            data = loaded.(variables{1});
        else
            error('Cannot identify FieldTrip data variable in %s.', ...
                filename);
        end
    end

    data = ft_checkdata(data, 'datatype', 'raw');

    if ~isfield(data, 'trialinfo')
        error('%s does not contain trialinfo.', filename);
    end

    %% --------------------------------------------------------
    % Select AV200 trials: bin 1 and bin 2
    %% --------------------------------------------------------

    all_bins = data.trialinfo(:,1);

    av200_mask = ...
        all_bins == 1 | ...
        all_bins == 2;

    original_trial_index = find(av200_mask);

    cfg = [];
    cfg.trials = original_trial_index;

    data200 = ft_selectdata(cfg, data);

    nTrials = numel(data200.trial);

    fprintf('AV200 trials: %d\n', nTrials);

    if nTrials == 0
        warning('%s has no AV200 trials. Skipping.', filename);
        continue;
    end

    %% --------------------------------------------------------
    % Condition coding
    %% --------------------------------------------------------

    bin_number = data200.trialinfo(:,1);

    congruency = nan(nTrials,1);
    condition  = strings(nTrials,1);

    % Congruent = 1
    congruency(bin_number == 1) = 1;
    condition(bin_number == 1) = "200C";

    % Incongruent = 0
    congruency(bin_number == 2) = 0;
    condition(bin_number == 2) = "200I";

    % Effect coding
    % Congruent   = +0.5
    % Incongruent = -0.5
    congruency_ec = congruency - 0.5;

    % Trial position covariate
    trial_z = zscore((1:nTrials)');

    %% --------------------------------------------------------
    % Check channel labels
    %% --------------------------------------------------------

    visual_ROI = visual_ROI_requested( ...
        ismember(visual_ROI_requested, data200.label));

    auditory_ROI = auditory_ROI_requested( ...
        ismember(auditory_ROI_requested, data200.label));

    n1_ROI = n1_ROI_requested( ...
        ismember(n1_ROI_requested, data200.label));

    if isempty(visual_ROI)
        error('Visual ROI channels were not found.');
    end

    if isempty(auditory_ROI)
        error('Auditory ROI channels were not found.');
    end

    if isempty(n1_ROI)
        error('N1 ROI channels were not found.');
    end

    visual_idx = find( ...
        ismember(data200.label, visual_ROI));

    auditory_idx = find( ...
        ismember(data200.label, auditory_ROI));

    n1_idx = find( ...
        ismember(data200.label, n1_ROI));

    fprintf('Visual ROI: %s\n', ...
        strjoin(visual_ROI, ', '));

    fprintf('Auditory ROI: %s\n', ...
        strjoin(auditory_ROI, ', '));

    fprintf('N1 ROI: %s\n', ...
        strjoin(n1_ROI, ', '));

    %% --------------------------------------------------------
    % Check time vectors
    %% --------------------------------------------------------

    time_alpha = data200.time{1};

    for tr = 2:nTrials
        if numel(data200.time{tr}) ~= numel(time_alpha) || ...
                any(abs(data200.time{tr} - time_alpha) > 1e-9)

            error(['Trials do not have identical time vectors. ' ...
                'Resampling or redefining trials is required.']);
        end
    end

    nTime = numel(time_alpha);

    %% ========================================================
    % 5. Band-pass filter and Hilbert transform
    %% ========================================================

    cfg = [];

    cfg.bpfilter  = 'yes';
    cfg.bpfreq    = alpha_band;
    cfg.bpfilttype = 'but';
    cfg.bpfiltord = 4;
    cfg.bpfiltdir = 'twopass';

    % Complex analytic signal
    cfg.hilbert = 'complex';

    % Padding reduces filtering edge effects
    cfg.padding = 2;
    cfg.padtype = 'mirror';

    data_alpha = ft_preprocessing(cfg, data200);

    %% ========================================================
    % 6. Extract trialwise phase and power time series
    %% ========================================================

    phase_visual_time = nan(nTrials, nTime);
    phase_auditory_time = nan(nTrials, nTime);

    power_visual_time = nan(nTrials, nTime);
    power_auditory_time = nan(nTrials, nTime);

    for tr = 1:nTrials

        %% ----------------------------------------------------
        % Visual ROI
        %% ----------------------------------------------------

        z_visual = ...
            data_alpha.trial{tr}(visual_idx,:);

        visual_amplitude = abs(z_visual);

        visual_amplitude(visual_amplitude == 0) = NaN;

        visual_unit_vectors = ...
            z_visual ./ visual_amplitude;

        % Circular average across channels
        visual_roi_vector = mean( ...
            visual_unit_vectors, ...
            1, ...
            'omitnan');

        phase_visual_time(tr,:) = ...
            angle(visual_roi_vector);

        % Raw analytic-signal power
        power_visual_time(tr,:) = mean( ...
            abs(z_visual).^2, ...
            1, ...
            'omitnan');

        %% ----------------------------------------------------
        % Auditory/frontotemporal ROI
        %% ----------------------------------------------------

        z_auditory = ...
            data_alpha.trial{tr}(auditory_idx,:);

        auditory_amplitude = abs(z_auditory);

        auditory_amplitude(auditory_amplitude == 0) = NaN;

        auditory_unit_vectors = ...
            z_auditory ./ auditory_amplitude;

        auditory_roi_vector = mean( ...
            auditory_unit_vectors, ...
            1, ...
            'omitnan');

        phase_auditory_time(tr,:) = ...
            angle(auditory_roi_vector);

        power_auditory_time(tr,:) = mean( ...
            abs(z_auditory).^2, ...
            1, ...
            'omitnan');
    end

%     %% ============================================================
% % Plot condition-wise phase and ITPC time courses
% %
% % Important:
% % Mean phase is meaningful only when phase concentration/ITPC
% % is sufficiently high. Therefore, always inspect phase and ITPC
% % together.
% %% ============================================================
% 
% trial_C = bin_number == 1;
% trial_I = bin_number == 2;
% 
% %% ------------------------------------------------------------
% % Visual ROI: circular mean vectors
% %% ------------------------------------------------------------
% 
% visual_vector_C = mean( ...
%     exp(1i .* phase_visual_time(trial_C,:)), ...
%     1, ...
%     'omitnan');
% 
% visual_vector_I = mean( ...
%     exp(1i .* phase_visual_time(trial_I,:)), ...
%     1, ...
%     'omitnan');
% 
% visual_mean_phase_C = angle(visual_vector_C);
% visual_mean_phase_I = angle(visual_vector_I);
% 
% visual_itpc_C = abs(visual_vector_C);
% visual_itpc_I = abs(visual_vector_I);
% 
% % Circular phase difference: C relative to I
% visual_phase_difference = angle( ...
%     visual_vector_C .* conj(visual_vector_I));
% 
% %% ------------------------------------------------------------
% % Auditory/frontotemporal ROI: circular mean vectors
% %% ------------------------------------------------------------
% 
% auditory_vector_C = mean( ...
%     exp(1i .* phase_auditory_time(trial_C,:)), ...
%     1, ...
%     'omitnan');
% 
% auditory_vector_I = mean( ...
%     exp(1i .* phase_auditory_time(trial_I,:)), ...
%     1, ...
%     'omitnan');
% 
% auditory_mean_phase_C = angle(auditory_vector_C);
% auditory_mean_phase_I = angle(auditory_vector_I);
% 
% auditory_itpc_C = abs(auditory_vector_C);
% auditory_itpc_I = abs(auditory_vector_I);
% 
% auditory_phase_difference = angle( ...
%     auditory_vector_C .* conj(auditory_vector_I));
% 
% %% ------------------------------------------------------------
% % Main figure
% %% ------------------------------------------------------------
% 
% fig_phase = figure( ...
%     'Name', sprintf('%s_alpha_phase_timecourse', subject_name), ...
%     'Position', [100 100 1300 850]);
% 
% tiledlayout(2,2, ...
%     'TileSpacing', 'compact', ...
%     'Padding', 'compact');
% 
% %% Visual mean phase
% nexttile;
% hold on;
% 
% plot(time_alpha, visual_mean_phase_C, ...
%     'LineWidth', 1.5);
% 
% plot(time_alpha, visual_mean_phase_I, ...
%     'LineWidth', 1.5);
% 
% xline(visual_onset, '--', 'Visual');
% xline(auditory_onset, '--', 'Auditory');
% 
% yline(0, ':');
% 
% ylim([-pi pi]);
% yticks([-pi -pi/2 0 pi/2 pi]);
% yticklabels({'-\pi','-\pi/2','0','\pi/2','\pi'});
% 
% xlabel('Time relative to auditory onset (s)');
% ylabel('Circular mean phase (rad)');
% title('Visual ROI alpha phase');
% 
% legend({'200C','200I'}, ...
%     'Location', 'best');
% 
% box off;
% 
% %% Visual ITPC
% nexttile;
% hold on;
% 
% plot(time_alpha, visual_itpc_C, ...
%     'LineWidth', 1.5);
% 
% plot(time_alpha, visual_itpc_I, ...
%     'LineWidth', 1.5);
% 
% xline(visual_onset, '--', 'Visual');
% xline(auditory_onset, '--', 'Auditory');
% 
% ylim([0 1]);
% 
% xlabel('Time relative to auditory onset (s)');
% ylabel('ITPC');
% title('Visual ROI phase concentration');
% 
% legend({'200C','200I'}, ...
%     'Location', 'best');
% 
% box off;
% 
% %% Auditory mean phase
% nexttile;
% hold on;
% 
% plot(time_alpha, auditory_mean_phase_C, ...
%     'LineWidth', 1.5);
% 
% plot(time_alpha, auditory_mean_phase_I, ...
%     'LineWidth', 1.5);
% 
% xline(visual_onset, '--', 'Visual');
% xline(auditory_onset, '--', 'Auditory');
% 
% yline(0, ':');
% 
% ylim([-pi pi]);
% yticks([-pi -pi/2 0 pi/2 pi]);
% yticklabels({'-\pi','-\pi/2','0','\pi/2','\pi'});
% 
% xlabel('Time relative to auditory onset (s)');
% ylabel('Circular mean phase (rad)');
% title('Frontotemporal ROI alpha phase');
% 
% legend({'200C','200I'}, ...
%     'Location', 'best');
% 
% box off;
% 
% %% Auditory ITPC
% nexttile;
% hold on;
% 
% plot(time_alpha, auditory_itpc_C, ...
%     'LineWidth', 1.5);
% 
% plot(time_alpha, auditory_itpc_I, ...
%     'LineWidth', 1.5);
% 
% xline(visual_onset, '--', 'Visual');
% xline(auditory_onset, '--', 'Auditory');
% 
% ylim([0 1]);
% 
% xlabel('Time relative to auditory onset (s)');
% ylabel('ITPC');
% title('Frontotemporal ROI phase concentration');
% 
% legend({'200C','200I'}, ...
%     'Location', 'best');
% 
% box off;
% 
% sgtitle(sprintf( ...
%     '%s: AV200 alpha phase and ITPC', ...
%     subject_name), ...
%     'Interpreter', 'none');
% 
% %% Save
% phase_figure_png = fullfile( ...
%     save_dir, ...
%     sprintf('%s_AV200_phase_ITPC_timecourse.png', ...
%     subject_name));
% 
% phase_figure_fig = fullfile( ...
%     save_dir, ...
%     sprintf('%s_AV200_phase_ITPC_timecourse.fig', ...
%     subject_name));
% 
% exportgraphics( ...
%     fig_phase, ...
%     phase_figure_png, ...
%     'Resolution', 300);
% 
% savefig(fig_phase, phase_figure_fig);
% 
% close(fig_phase);

    %% ========================================================
    % 7. Extract phase at theoretically defined time points
    %% ========================================================

    [~, idx_phase_previsual] = min( ...
        abs(time_alpha - phase_previsual_time));

    [~, idx_phase_preauditory] = min( ...
        abs(time_alpha - phase_preauditory_time));

    actual_phase_previsual_time = ...
        time_alpha(idx_phase_previsual);

    actual_phase_preauditory_time = ...
        time_alpha(idx_phase_preauditory);

    fprintf('Previsual phase time: %.4f s\n', ...
        actual_phase_previsual_time);

    fprintf('Pre-auditory phase time: %.4f s\n', ...
        actual_phase_preauditory_time);

    %% Visual phase before visual onset
    phase_visual_previsual = ...
        phase_visual_time(:,idx_phase_previsual);

    %% Visual phase before auditory onset
    phase_visual_preauditory = ...
        phase_visual_time(:,idx_phase_preauditory);

    %% Frontotemporal phase before auditory onset
    phase_auditory_preauditory = ...
        phase_auditory_time(:,idx_phase_preauditory);

    %% Sine and cosine components

    phase_visual_previsual_sin = ...
        sin(phase_visual_previsual);

    phase_visual_previsual_cos = ...
        cos(phase_visual_previsual);

    phase_visual_preauditory_sin = ...
        sin(phase_visual_preauditory);

    phase_visual_preauditory_cos = ...
        cos(phase_visual_preauditory);

    phase_auditory_preauditory_sin = ...
        sin(phase_auditory_preauditory);

    phase_auditory_preauditory_cos = ...
        cos(phase_auditory_preauditory);

    %% ========================================================
    % 8. Extract window-averaged alpha power
    %% ========================================================

    idx_power_previsual_visual = ...
        time_alpha >= power_previsual_visual_win(1) & ...
        time_alpha <= power_previsual_visual_win(2);

    idx_power_postvisual_visual = ...
        time_alpha >= power_postvisual_visual_win(1) & ...
        time_alpha <= power_postvisual_visual_win(2);

    idx_power_preauditory_auditory = ...
        time_alpha >= power_preauditory_auditory_win(1) & ...
        time_alpha <= power_preauditory_auditory_win(2);

    if ~any(idx_power_previsual_visual)
        error('Previsual power window was not found.');
    end

    if ~any(idx_power_postvisual_visual)
        error('Postvisual visual power window was not found.');
    end

    if ~any(idx_power_preauditory_auditory)
        error('Pre-auditory auditory power window was not found.');
    end

    %% Average raw power first, then log-transform

    power_previsual_visual_raw = mean( ...
        power_visual_time(:,idx_power_previsual_visual), ...
        2, ...
        'omitnan');

    power_postvisual_visual_raw = mean( ...
        power_visual_time(:,idx_power_postvisual_visual), ...
        2, ...
        'omitnan');

    power_preauditory_auditory_raw = mean( ...
        power_auditory_time(:,idx_power_preauditory_auditory), ...
        2, ...
        'omitnan');

    power_previsual_visual_log = ...
        10 .* log10(power_previsual_visual_raw);

    power_postvisual_visual_log = ...
        10 .* log10(power_postvisual_visual_raw);

    power_preauditory_auditory_log = ...
        10 .* log10(power_preauditory_auditory_raw);

    %% ========================================================
    % 9. Extract N1 amplitude
    %% ========================================================

    n1_amplitude = nan(nTrials,1);

    for tr = 1:nTrials

        n1_time_idx = ...
            data200.time{tr} >= n1_win(1) & ...
            data200.time{tr} <= n1_win(2);

        if ~any(n1_time_idx)
            warning('N1 window missing in trial %d.', tr);
            continue;
        end

        n1_amplitude(tr) = mean( ...
            data200.trial{tr}(n1_idx,n1_time_idx), ...
            'all', ...
            'omitnan');
    end

    %% ========================================================
    % 10. Create trial-level table
    %% ========================================================

    subject_column = repmat( ...
        string(subject_name), ...
        nTrials, ...
        1);

    trial_number = (1:nTrials)';

    result_table = table( ...
        subject_column, ...
        trial_number, ...
        original_trial_index, ...
        bin_number, ...
        condition, ...
        congruency, ...
        congruency_ec, ...
        trial_z, ...
        phase_visual_previsual, ...
        phase_visual_previsual_sin, ...
        phase_visual_previsual_cos, ...
        phase_visual_preauditory, ...
        phase_visual_preauditory_sin, ...
        phase_visual_preauditory_cos, ...
        phase_auditory_preauditory, ...
        phase_auditory_preauditory_sin, ...
        phase_auditory_preauditory_cos, ...
        power_previsual_visual_log, ...
        power_postvisual_visual_log, ...
        power_preauditory_auditory_log, ...
        n1_amplitude, ...
        'VariableNames', { ...
        'subject', ...
        'trial', ...
        'original_trial', ...
        'bin', ...
        'condition', ...
        'congruency', ...
        'congruency_ec', ...
        'trial_z', ...
        'phase_visual_previsual_rad', ...
        'phase_visual_previsual_sin', ...
        'phase_visual_previsual_cos', ...
        'phase_visual_preauditory_rad', ...
        'phase_visual_preauditory_sin', ...
        'phase_visual_preauditory_cos', ...
        'phase_auditory_preauditory_rad', ...
        'phase_auditory_preauditory_sin', ...
        'phase_auditory_preauditory_cos', ...
        'power_previsual_visual_log', ...
        'power_postvisual_visual_log', ...
        'power_preauditory_auditory_log', ...
        'N1_amplitude'});

    %% ========================================================
    % 11. Save settings
    %% ========================================================

    analysis_settings = struct();

    analysis_settings.alpha_band = alpha_band;

    analysis_settings.visual_ROI = visual_ROI;
    analysis_settings.auditory_ROI = auditory_ROI;
    analysis_settings.n1_ROI = n1_ROI;

    analysis_settings.visual_onset = visual_onset;
    analysis_settings.auditory_onset = auditory_onset;

    analysis_settings.phase_previsual_time = ...
        actual_phase_previsual_time;

    analysis_settings.phase_preauditory_time = ...
        actual_phase_preauditory_time;

    analysis_settings.power_previsual_visual_win = ...
        power_previsual_visual_win;

    analysis_settings.power_postvisual_visual_win = ...
        power_postvisual_visual_win;

    analysis_settings.power_preauditory_auditory_win = ...
        power_preauditory_auditory_win;

    analysis_settings.n1_win = n1_win;

    analysis_settings.selected_bins = [1 2];
    analysis_settings.condition_labels = {'200C','200I'};

    % Recommended short phase window for the AV200 group-level
    % postvisual phase x congruency LME.
    analysis_settings.recommended_postvisual_phase_win = ...
        [-0.120 -0.080];

    %% ========================================================
    % 12. Save participant results
    %% ========================================================

    output_mat = fullfile( ...
        save_dir, ...
        sprintf('%s_AV200_alpha_state.mat', ...
        subject_name));

    output_csv = fullfile( ...
        save_dir, ...
        sprintf('%s_AV200_alpha_state.csv', ...
        subject_name));

    save( ...
        output_mat, ...
        'data200', ...
        'result_table', ...
        'analysis_settings', ...
        'time_alpha', ...
        'phase_visual_time', ...
        'phase_auditory_time', ...
        'power_visual_time', ...
        'power_auditory_time', ...
        '-v7.3');

    writetable(result_table, output_csv);

    fprintf('Saved:\n%s\n', output_mat);

end

fprintf('\nAll AV200 alpha-state extractions completed.\n');