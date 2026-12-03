function RFmapping_core_fm(params)
% ON RF mapping from the saved position and head direction at each trial onset.

    onlyReadGoodUnits = params.onlyReadGoodUnits;
    isFineResolution = params.isFineResolution;
    date = params.date;
    probelist = params.probelist;
    sessionList = params.sessionList;

    total_deg = params.total_deg;
    screenWidthPix = params.screenWidthPix;
    screenHeightPix = 240; % Height of the original cylinder stimulus texture.
    if isfield(params, 'screenHeightPix')
        screenHeightPix = params.screenHeightPix;
    end
    screenDeg = params.screenDeg;

    VSTimeWindow = params.VSTimeWindow;
    nbins = params.nbins;

    saveinJson = params.saveinjson;
    timeBinWidthMs = diff(VSTimeWindow) * 1000 / nbins;

    timeFolder = sprintf('%g_%g_%gms', ...
        VSTimeWindow(1) * 1000, VSTimeWindow(2) * 1000, timeBinWidthMs);
    if onlyReadGoodUnits
        unitSelectionFolder = 'good';
    else
        unitSelectionFolder = 'all';
    end

    pxPerDeg = screenWidthPix / screenDeg;
    screenCenterDeg = screenDeg / 2;

    if saveinJson
        fileExtension = '.json';
    else
        fileExtension = '.rfmap';
    end


    mapKind = 'free_moving';


    % Extract stimulus timing.

    for session_raw = sessionList
        session = ['_', char(session_raw)];

        sessionID = [date, session];

        fprintf('===========================\n');
        fprintf('Working on session: %s\n', sessionID);

        base_dir = [params.base_dir, date, '/', sessionID, '/'];

        trials_data_mat = [base_dir, date, '.mat'];
        trials = load(trials_data_mat).trials;
        dataDir = fullfile(base_dir, 'data');
        trialEdges = readNPY(fullfile(dataDir, 'on_list_times.npy'));
        calibrationFile = fullfile(base_dir, [date '.calib']);
        pose = RFmapping_npy_geometry(dataDir, trials, trialEdges, pxPerDeg, ...
            calibrationFile);
        trialEdges = trialEdges(:);
        pulseNum = numel(trials);
        VisStim = struct;
        VisStim.periods = [trialEdges(1:end-1), trialEdges(2:end)];
        VisStim.duration = diff(trialEdges);
        VisStim.PosX = (pose.egoCenterDeg + screenCenterDeg) * pxPerDeg;
        VisStim.PosY = [trials(1:pulseNum).Square_PositionY].';
        VisStim.Lum = [trials(1:pulseNum).Square_Luminance].';

        squareWidthPix = pose.egoWidthDeg * pxPerDeg;
        xPositions = 0:(screenWidthPix - 1);
        yPositions = unique(VisStim.PosY);

        y_num = length(yPositions);
        fullHeightBar = isscalar(yPositions); % Historical FM protocol uses full-height bars.
        if isfield(params, 'fullHeightBarSessions')
            fullHeightBar = fullHeightBar && ismember(str2double(session_raw), params.fullHeightBarSessions);
        end
        pixelMask = RFmapping_trial_spatial_mask(VisStim, ...
            xPositions, yPositions, true, ...
            false, squareWidthPix, [], screenWidthPix, 1);
        coveredTrials = full(any(pixelMask, 2));
        pixelMask = pixelMask(coveredTrials, :);
        onsets = VisStim.periods(coveredTrials, 1);
        pixelPresentations = full(sum(pixelMask, 1)).';
        pixelsPerBin = 32;
        if isFineResolution
            x_num = screenWidthPix;
            xPositionsForJson = xPositions;
            rawCountMask = pixelMask;
            rateTimeBins = 1;
        else
            x_num = screenWidthPix / pixelsPerBin;
            binWidthDeg = total_deg / x_num;
            xPositionsForJson = -total_deg / 2 + ((0:x_num-1) + 0.5) * binWidthDeg;
            % The raw-count export counts a covering trial once per spatial bin.
            rawCountMask = RFmapping_coarsen_trial_spatial_mask( ...
                pixelMask, y_num, screenWidthPix, pixelsPerBin);
            rateTimeBins = nbins;
        end
        occupancyTimeSec = reshape(VisStim.duration(coveredTrials).' * rawCountMask, ...
            y_num, x_num);
        stimulusPresentationCounts = reshape(full(sum(rawCountMask, 1)), ...
            y_num, x_num);

        for probe = probelist
            fprintf('===========================\n')
            fprintf('Probe%s\n', probe);

            kilosort_folder = [base_dir, 'kilosort/Probe', probe, '/kilosort', session, '/'];
            clusterKSLabelFile = [kilosort_folder, 'cluster_KSLabel.tsv'];
            spikeClustersFile = [kilosort_folder, 'spike_clusters.npy'];
            spikeTimesFile = [base_dir, 'data/probe', probe, '/adc_spike_time.npy'];
            save_dir = fullfile(base_dir, 'data/rfmapping_cw', unitSelectionFolder, ...
                timeFolder, ['Probe', probe], mapKind);

            [spikeTimes, spikeClusters, clusterIds, clusterKSLabels] = ReadSpikeData( ...
                spikeTimesFile, spikeClustersFile, clusterKSLabelFile);

            goodUnits = clusterIds(strcmp(clusterKSLabels, 'good'));

            unitPool = unique(spikeClusters);
            if onlyReadGoodUnits
                unitPool = intersect(unitPool, goodUnits);
            end

            unitNum = size(unitPool, 1);
            spikeTimesByUnit = RFmapping_group_spike_times(spikeTimes, spikeClusters, unitPool);
            unitsSpikeCounts = zeros(unitNum, y_num, x_num, nbins);
            unitsRateHz = zeros(unitNum, y_num, x_num, rateTimeBins);
            parfor k = 1:unitNum
                trialSpikeCounts = sparse(RFmapping_trial_spike_counts( ...
                    spikeTimesByUnit{k}, onsets, VSTimeWindow, nbins));
                spatialSpikeCounts = full(rawCountMask.' * trialSpikeCounts);
                unitsSpikeCounts(k, :, :, :) = reshape(spatialSpikeCounts, ...
                    1, y_num, x_num, nbins);
                if isFineResolution
                    rateHz = sum(spatialSpikeCounts, 2) ./ (pixelPresentations * diff(VSTimeWindow));
                else
                    pixelCounts = full(pixelMask.' * trialSpikeCounts);
                    pixelHz = pixelCounts ./ (pixelPresentations * (timeBinWidthMs / 1000));
                    % Normalize each pixel before giving observed pixels equal spatial weight.
                    rateHz = mean(reshape(pixelHz, y_num, pixelsPerBin, x_num, nbins), 2, 'omitnan');
                end
                unitsRateHz(k, :, :, :) = reshape(rateHz, 1, y_num, x_num, rateTimeBins);
                fprintf('done %d out of %d\n', k, unitNum);
            end

            % Rows x columns x units, in Hz for both CSV and PDF.
            rfMaps = flip(permute(mean(unitsRateHz, 4), [2 3 1]), 1);

            unitsSpikeCountsJson = struct;
            unitsSpikeCountsJson.unitsSpikeCounts = unitsSpikeCounts;
            unitsSpikeCountsJson.unitsSpikeCountsSize = [unitNum, y_num, x_num, nbins];
            unitsSpikeCountsJson.unitPool = unitPool;
            unitsSpikeCountsJson.xPositions = xPositionsForJson;
            unitsSpikeCountsJson.screenWidthPix = screenWidthPix;
            unitsSpikeCountsJson.screenHeightPix = screenHeightPix;
            unitsSpikeCountsJson.screenDeg = screenDeg;
            unitsSpikeCountsJson.fullHeightBar = fullHeightBar;
            if isFineResolution
                unitsSpikeCountsJson.xCoordinateUnits = 'pixel_index';
            else
                unitsSpikeCountsJson.xCoordinateUnits = 'degrees';
            end
            unitsSpikeCountsJson.yPositions = yPositions;
            unitsSpikeCountsJson.VSTimeWindow = VSTimeWindow;
            unitsSpikeCountsJson.timeBinWidthMs = timeBinWidthMs;
            unitsSpikeCountsJson.timeBinEdges = linspace(VSTimeWindow(1), VSTimeWindow(2), nbins + 1);
            unitsSpikeCountsJson.responseUnits = 'spike_count';
            unitsSpikeCountsJson.responseNormalization = 'none';
            unitsSpikeCountsJson.occupancyTimeSec = occupancyTimeSec;
            unitsSpikeCountsJson.stimulusPresentationCounts = stimulusPresentationCounts;
            unitsSpikeCountsJson.rfCoordinateConvention = pose.convention;
            unitsSpikeCountsJson.hdToClockwiseSign = pose.hdToClockwiseSign;
            unitsSpikeCountsJson.calibrationPath = char(java.io.File(calibrationFile).getCanonicalPath());

            % validate the data for json file output
            assert(length(xPositionsForJson) == size(unitsSpikeCounts, 3));
            assert(isequal(size(occupancyTimeSec), [y_num, x_num]));

            if exist(save_dir, 'dir') ~= 7
                mkdir(save_dir);
            end
            jsonFileName = [mapKind, '_', sessionID, fileExtension];
            if ~isFineResolution
                rateSource = unitsSpikeCountsJson;
                % The RF source schema uses this array key for both counts and declared Hz.
                rateSource.unitsSpikeCounts = unitsRateHz;
                rateSource.responseUnits = 'Hz';
                rateSource.responseNormalization = 'presentation_count_time';
                rateSource.pixelRateAggregation = 'arithmetic_mean_of_observed_native_pixel_rates';
                rateSource.pixelsPerBin = pixelsPerBin;
                rateSource.nativePixelPresentationCounts = reshape(pixelPresentations, y_num, screenWidthPix);
                rateDir = fullfile(save_dir, 'pixel_mean_hz');
                if ~isfolder(rateDir)
                    mkdir(rateDir);
                end
                WriteRfSource(fullfile(rateDir, jsonFileName), rateSource);
                unitsSpikeCountsJson.pixelMeanRateFile = fullfile('pixel_mean_hz', jsonFileName);
            end
            WriteRfSource(fullfile(save_dir, jsonFileName), unitsSpikeCountsJson);

            csvFile = fullfile(save_dir, 'response.csv');
            SaveRfPatternCsv(rfMaps, unitPool, csvFile, total_deg, ...
                occupancyTimeSec);

            xCenterDeg = xPositionsForJson;
            if isFineResolution
                xCenterDeg = (xCenterDeg + 0.5) / pxPerDeg - screenCenterDeg;
            end
            SaveRfPatternPdf(save_dir, xCenterDeg, yPositions, screenWidthPix, ...
                screenHeightPix, screenDeg, trials(1).Square_Size, fullHeightBar, 'ON', params);
        end
    end
end

function WriteRfSource(fileName, source)
    jsonText = jsonencode(source);
    stagingFile = tempname(fileparts(fileName));
    fid = fopen(stagingFile, 'w');
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s', jsonText);
    clear cleanup
    movefile(stagingFile, fileName, 'f');
end

% Build the csv file for python

function SaveRfPatternCsv(rfMaps, unitPool, csvFile, total_deg, ...
        occupancyTimeSec)

    innerBlankRows = 4;
    polarPadRows = 1;
    occupancyMap = flipud(occupancyTimeSec);
    [rfRows, rfCols, unitNum] = size(rfMaps);
    rowCount = unitNum * rfRows * rfCols;

    unit_index = zeros(rowCount, 1);
    unit_id = zeros(rowCount, 1);
    row = zeros(rowCount, 1);
    col = zeros(rowCount, 1);
    rf_value = zeros(rowCount, 1);
    occupancy_time_sec = zeros(rowCount, 1);
    theta_start_deg = zeros(rowCount, 1);
    theta_end_deg = zeros(rowCount, 1);
    r_inner = zeros(rowCount, 1);
    r_outer = zeros(rowCount, 1);
    rf_rows = rfRows * ones(rowCount, 1);
    rf_cols = rfCols * ones(rowCount, 1);
    total_deg_col = total_deg * ones(rowCount, 1);
    inner_blank_rows = innerBlankRows * ones(rowCount, 1);
    polar_plot_radius = (innerBlankRows + rfRows + polarPadRows) * ones(rowCount, 1);

    thetaEdges = linspace(90 + total_deg / 2, 90 - total_deg / 2, rfCols + 1);
    rEdges = innerBlankRows:(innerBlankRows + rfRows);

    idx = 1;
    for k = 1:unitNum
        rf = rfMaps(:, :, k);
        for rr = 1:rfRows
            for cc = 1:rfCols
                unit_index(idx) = k;
                unit_id(idx) = unitPool(k);
                row(idx) = rr;
                col(idx) = cc;
                rf_value(idx) = rf(rr, cc);
                occupancy_time_sec(idx) = occupancyMap(rr, cc);
                theta_start_deg(idx) = thetaEdges(cc);
                theta_end_deg(idx) = thetaEdges(cc + 1);
                r_inner(idx) = rEdges(rr);
                r_outer(idx) = rEdges(rr + 1);
                idx = idx + 1;
            end
        end
    end

    T = table(unit_index, unit_id, row, col, rf_value, ...
        occupancy_time_sec, theta_start_deg, theta_end_deg, r_inner, ...
        r_outer, rf_rows, rf_cols, total_deg_col, inner_blank_rows, ...
        polar_plot_radius);
    T.response_units = repmat("Hz", rowCount, 1);
    writetable(T, csvFile);
end
