function RFmapping_fm
    params.onlyReadGoodUnits = true;

    % Free-moving RF: native pixels when true, square-size bins when false.
    params.isFineResolution = false;
    params.saveinjson = false;

    % Generate on_list_times.npy and adc_spike_time.npy before running.
    % Free moving also uses data/position_trials_time.npy (N x 2 XY, mm)
    % and data/hd_trials_times.npy (N calibrated head-direction offsets, pixels).
    % Change this session block before each run.
    params.base_dir = '/mnt/senzailab/Kai/#Recording/m19/';
    params.date = '260827';
    params.sessionList = "10";
    params.probelist = 'A';
    % params.calibFile = '260827.calib'; % Only screen_diamter is used (mm).

    % Time relative to stimulus onset, in seconds.
    params.VSTimeWindow = [-0.1 0.4];
    timeBinWidthMs = 1;
    params.nbins = round(diff(params.VSTimeWindow) * 1000 / timeBinWidthMs);

    params.total_deg = 360;
    params.screenWidthPix = 960;
    params.screenDeg = 360;

    addpath(fullfile(fileparts(mfilename('fullpath')), 'Utils'));
    RFmapping_core_fm(params);
end
