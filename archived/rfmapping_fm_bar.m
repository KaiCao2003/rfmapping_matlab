function rfmapping_fm_bar
    % Run freemoving.ipynb first to generate data/camera_frame_times.npy.
    % The .mat keeps the legacy Square_* fields. Square_PositionY must be 0.
    params.base_dir = '/mnt/senzailab/Kai/#Recording/m19/';
    params.date = '260827';
    params.session = '10';
    params.probe = 'A';
    params.rigidBodyName = 'hp4';

    % One-dimensional, ON-only, head-centric vertical-bar RF parameters.
    params.VSTimeWindow = [-0.1 0.4];
    params.timeBinSec = 0.001;
    params.barBinWidthDeg = 3;

    sessionSuffix = ['_', params.session];
    sessionID = [params.date, sessionSuffix];
    sessionDir = fullfile(params.base_dir, params.date, sessionID);
    probeID = ['Probe', params.probe];
    kilosortDir = fullfile(sessionDir, 'kilosort', probeID, ...
        ['kilosort', sessionSuffix]);

    params.calibPath = fullfile(sessionDir, '260821.calib');
    params.motiveCsvPath = fullfile(sessionDir, [params.date, '.csv']);
    params.cameraFrameTimesPath = fullfile(sessionDir, 'data', ...
        'camera_frame_times.npy');
    params.onListTimesPath = fullfile(sessionDir, 'data', 'on_list_times.npy');
    params.stimulusMatPath = fullfile(sessionDir, [params.date, '.mat']);
    params.spikeTimePath = fullfile(sessionDir, 'data', ...
        ['probe', params.probe], 'adc_spike_time.npy');
    params.spikeClusterPath = fullfile(kilosortDir, 'spike_clusters.npy');
    params.clusterInfoPath = fullfile(kilosortDir, 'cluster_KSLabel.tsv');

    timeBinWidthMs = params.timeBinSec * 1000;
    timeFolder = sprintf('%g_%g_%gms', ...
        params.VSTimeWindow(1) * 1000, params.VSTimeWindow(2) * 1000, ...
        timeBinWidthMs);
    outputDir = fullfile(sessionDir, 'data', 'rfmapping', 'good', ...
        timeFolder, probeID);
    params.rfmapOutputPath = fullfile(outputDir, sprintf( ...
        'regular_unitsSpikeCounts_%s_vertical_bar_pooled_bin%gdeg.rfmap', ...
        sessionID, params.barBinWidthDeg));

    fprintf('===========================\n');
    fprintf('Working on free-moving vertical-bar session: %s\n', sessionID);
    fprintf('%s\n', probeID);
    fprintf('Output: %s\n', params.rfmapOutputPath);

    addpath(fullfile(fileparts(mfilename('fullpath')), 'Utils'));
    rfmapping_core_fm_bar(params);
end
