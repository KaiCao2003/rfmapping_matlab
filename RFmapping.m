function RFmapping
    % RF files use indexed, compressed NPZ storage with a .rfmap extension.
    
    params.onlyReadGoodUnits = true;

    % Run the shared Python RF detector once for each generated map.
    params.runRfDetection = true;
    params.rfPythonExecutable = '/home/kai/.virtualenvs/rfmapping/bin/python';
    params.rfPythonScript = '/home/kai/Developer/rfmapping/locate_rf.py';
    params.rfTimeRange = [0 0.2];
    params.maxZeroBins = 2;
    params.rfSigma2d = [4.5 -3]; % Excitatory and inhibitory signed thresholds.
    params.rfSigma1d = [1 -0.75];
    params.rfReference2d = 'bottom_row'; % Pool the bottom two rows for mean and SD.
    params.rfSmoothing2d = true; % GUI smoothing1 after raw QC, before the 2-D baseline.
    params.rfSurroundDecay = 0;
    params.dropBins = 1; % Independent 1-D component cutoff.
    params.dropBins2d = [2 2]; % Excitatory and inhibitory 2-D component cutoffs.
    params.rfWrapX = true;
    params.rfPlotWorkers = 8;
    
    % only ONE true
    params.isBackgroundMoving = false;
    params.isAllocentricPixelBins = false;
    params.isRotation = true;

    % Stimulus geometry. For vertical bars, set all three coordinate flags above false.
    params.isVerticalBar = false;
    params.barBinWidthDeg = 3;

    params.isFineResolution = false; % Applies only to egocentric, rotation, and allocentric pixel-bin maps.

    params.isUseRealCoordinate = true;
    
    % Run the python code to get on_list_time.npy and adc_spike_times.npy (not from pipeline)
    % CHANGE BELOW BEFORE EVERY RUN ahhhhh
    
    is_on = true;
    is_off = false;

    params.base_dir = '/mnt/senzailab/Kai/#Recording/m22/';
    params.date = '261008';
    params.probelist = 'A';

    params.sessionList = [7];
    params.fullHeightBarSessions = [3 10]; % Bar-stimulus sessions on this recording day.
    params.rotationBinCount = 30; % Set to 120 for a separate 3-degree rotate map.

    % VS time window in seconds, relative to stimulus onset.
    % 
    % params.VSTimeWindow = [0 0.2];
    params.VSTimeWindow = [-0.1 0.4];
    timeBinWidthMs = 1;
   

    params.total_deg = 360;
    
    % input paras verification
    assert(sum([params.isBackgroundMoving, params.isAllocentricPixelBins, params.isRotation]) <= 1, ...
    'No more than one of the flags can be true');
    
    % Sign of the displayed background offset. Passive rotation uses VS minus onset HD.
    params.rotationOffsetSign = +1;

    windowWidthMs = diff(params.VSTimeWindow) * 1000;
    nbinsExact = windowWidthMs / timeBinWidthMs;
    assert(abs(nbinsExact - round(nbinsExact)) < 1e-9, ...
        'VSTimeWindow width %.6g ms is not divisible by timeBinWidthMs %.6g ms.', ...
        windowWidthMs, timeBinWidthMs);

    params.nbins = round(nbinsExact);
    fprintf('time bin is %d ms/bin\n', timeBinWidthMs);
    fprintf('In total of %d bins\n', params.nbins);

    % 360 Screen info, do need to change. 
    params.screenWidthPix = 960;
    params.screenHeightPix = 240;
    params.screenDeg = 360;

    addpath(fullfile(fileparts(mfilename('fullpath')), 'Utils'));

    if is_on
        fprintf('----- Working on On RF ----- \n');
        params.lum = 1;
        RFmapping_core(params);
    end

    if is_off
        fprintf('----- Working on Off RF ----- \n');
        params.lum = 0;
        RFmapping_core(params);
    end


end
