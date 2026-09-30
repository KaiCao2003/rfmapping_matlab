function params = hd_baseline_params
% Explicit configuration for m19 / 260827 / ProbeA. Run on hhw9l84.
    params.dataRoot = '/mnt/senzailab/Kai/#Recording/m19/260827';
    params.session = 10;
    params.baselineSessions = [9 10];
    params.date = '260827';
    params.probe = 'A';
    params.rigidBody = 'hp4';
    params.onlyGoodUnits = true;
    params.subtractBaseline = true;
    params.hdBinWidthDeg = 12;
    params.greySettlingSec = 0.3;
    params.timeWindowSec = [-0.1 0.4];
    params.timeBinSec = 0.001;
    params.fineResolution = false;
    params.screenWidthPix = 960;
    params.screenDeg = 360;
    params.cameraChannel = 2; % MATLAB index; ADC channel 1 in Python.
    params.cameraThreshold = 11000;
    params.adcChannelCount = 12;
    params.runId = ['260827_10_ProbeA_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))];
    params.outputRoot = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'runs');
end
