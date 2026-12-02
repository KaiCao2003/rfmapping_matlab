function RFmapping_fm
    params.onlyReadGoodUnits = true;

    % Free-moving RF: native pixels when true, square-size bins when false.
    params.isFineResolution = false;
    params.saveinjson = false;

    % matlab.ipynb exports data/rf_pose_cw.mat, with trial angles in degrees
    % and eye XY in Motive units. adc_spike_time.npy uses the same ADC clock.
    params.base_dir = '/mnt/senzailab/Kai/#Recording/m24/';
    params.date = '261103';
    params.sessionList = "10";
    params.probelist = 'A';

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
