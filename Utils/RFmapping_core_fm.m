function RFmapping_core_fm(params)
% ON RF mapping from headplate XY and clockwise HD at each ADC onset.

    onlyReadGoodUnits = params.onlyReadGoodUnits;
    isFineResolution = params.isFineResolution;
    date = params.date;
    probelist = params.probelist;
    sessionList = params.sessionList;

    total_deg = params.total_deg;
    screenWidthPix = params.screenWidthPix;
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
        pose = RFmapping_load_cw_pose(base_dir, sessionID, trials, true);
        pulseNum = numel(trials);
        VisStim = struct;
        VisStim.periods = [pose.trialOnset, pose.trialOnset + pose.trialDuration];
        VisStim.duration = pose.trialDuration;
        VisStim.PosX = (pose.egoCenterDeg + screenCenterDeg) * pxPerDeg;
        VisStim.PosY = [trials(1:pulseNum).Square_PositionY].';
        VisStim.Lum = [trials(1:pulseNum).Square_Luminance].';

        squareWidthPix = pose.egoWidthDeg * pxPerDeg;
        xPositions = 0:(screenWidthPix - 1);
        yPositions = unique(VisStim.PosY);

        y_num = length(yPositions);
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
            unitsSpikeCountsJson.yPositions = yPositions;
            unitsSpikeCountsJson.VSTimeWindow = VSTimeWindow;
            unitsSpikeCountsJson.timeBinWidthMs = timeBinWidthMs;
            unitsSpikeCountsJson.timeBinEdges = linspace(VSTimeWindow(1), VSTimeWindow(2), nbins + 1);
            unitsSpikeCountsJson.responseUnits = 'spike_count';
            unitsSpikeCountsJson.responseNormalization = 'none';
            unitsSpikeCountsJson.occupancyTimeSec = occupancyTimeSec;
            unitsSpikeCountsJson.stimulusPresentationCounts = stimulusPresentationCounts;
            unitsSpikeCountsJson.rfCoordinateConvention = pose.convention;
            unitsSpikeCountsJson.calibrationPath = pose.calibrationPath;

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

            % Generate one RF-map PDF per unit.
            savePdfDir = fullfile(save_dir, 'pdf');
            if exist(savePdfDir, 'dir') ~= 7
                mkdir(savePdfDir);
            end

            parfor k = 1:unitNum

                u = unitPool(k);
                rf = rfMaps(:, :, k);
                [rfRows, rfCols] = size(rf);
                innerBlankRows = 4;
                polarPadRows = 1;
                polarPlotRadius = innerBlankRows + rfRows + polarPadRows;
                if isFineResolution
                    plotHeight = 3;
                    leftWidth = 16;
                    polarSize = 9;
                else
                    leftWidth = 16;
                    binSize = leftWidth / rfCols;
                    plotHeight = rfRows * binSize;
                    polarSize = 2 * polarPlotRadius * binSize;
                end
                figHeight = polarSize + 2.8;
                figWidth = leftWidth + polarSize + 4.5;
                fig = figure('Visible','off','Units','centimeters', ...
                    'Position',[23.336,4.3,figWidth,figHeight], 'Color','white', ...
                    'DefaultAxesColor','white', 'DefaultTextColor','black', ...
                    'DefaultAxesXColor','black', 'DefaultAxesYColor','black');

                leftAx = axes('Parent',fig,'Units','centimeters', ...
                    'Position',[1.1,1.0 + (polarSize - plotHeight) / 2,leftWidth,plotHeight]);
                imagesc(leftAx, rf, 'AlphaData', isfinite(rf));
                set(leftAx, 'YDir','normal', 'TickDir','out', 'Box','off');
                leftAx.Toolbar.Visible = 'off';
                % Reserve white for bins with no presentations.
                colormap(fig, 0.85 * gray(256));
                rateBar = colorbar(leftAx,'Color','black');
                rateBar.Units = 'centimeters';
                rateBar.Position = [leftWidth+1.4, 1.0+polarSize/4, 0.3, polarSize/2];
                rateBar.Label.String = 'Firing rate (Hz)';
                if isFineResolution
                    axis(leftAx,'tight');
                else
                    axis(leftAx,'image');
                end
                title(leftAx,'ON onset RFmap');
                colorLimits = get(leftAx,'CLim');

                polarAx = axes('Parent',fig,'Units','centimeters','Position',[leftWidth+3.2,1.0,polarSize,polarSize]);
                polarAx.Toolbar.Visible = 'off';
                hold(polarAx,'on');
                thetaEdges = deg2rad(linspace(90 + total_deg/2, 90 - total_deg/2, rfCols + 1));
                rEdges = innerBlankRows:(innerBlankRows + rfRows);
                nArc = 16;
                for row = 1:rfRows
                    for col = 1:rfCols
                        if isnan(rf(row,col))
                            continue
                        end
                        thetaCell = linspace(thetaEdges(col), thetaEdges(col + 1), nArc);
                        xPatch = [rEdges(row + 1) .* cos(thetaCell), rEdges(row) .* cos(fliplr(thetaCell))];
                        yPatch = [rEdges(row + 1) .* sin(thetaCell), rEdges(row) .* sin(fliplr(thetaCell))];
                        patch(polarAx,'XData',xPatch,'YData',yPatch,'CData',rf(row,col), ...
                            'FaceColor','flat','EdgeColor','none');
                    end
                end
                axis(polarAx,'equal');
                axis(polarAx,'off');
                xlim(polarAx,[-polarPlotRadius polarPlotRadius]);
                ylim(polarAx,[-polarPlotRadius polarPlotRadius]);
                set(polarAx,'CLim',colorLimits);
                title(polarAx,'Polar RFmap');

                sgtitle(sprintf('Unit %d', u));
                unitPdf = fullfile(savePdfDir, sprintf('unit_%d.pdf', u));
                exportgraphics(fig, unitPdf, 'ContentType', 'image', 'BackgroundColor', 'white');
                close(fig);
                fprintf('pdf done %d out of %d\n', k, unitNum);
            end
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
