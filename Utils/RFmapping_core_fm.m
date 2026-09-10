function RFmapping_core_fm(params)
% ON RF mapping with per-trial free-moving XY and calibrated pixel HD.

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


    mapPrefix = 'regular';

    mapSuffix = 'free_moving';


    % Extract stimulus timing.

    for session_raw = sessionList
        session = ['_', char(session_raw)];

        sessionID = [date, session];

        fprintf('===========================\n');
        fprintf('Working on session: %s\n', sessionID);

        base_dir = [params.base_dir, date, '/', sessionID, '/'];

        trials_data_mat = [base_dir, date, '.mat'];
        trials_mat_adc = [base_dir, 'data/on_list_times.npy'];

        trials = load(trials_data_mat).trials;
        trials_time = readNPY(trials_mat_adc);
        % One XY position and calibrated pixel HD offset per trial.
        hdOffsetPix = readNPY([base_dir, 'data/hd_trials_times.npy']);
        positionXYMm = readNPY([base_dir, 'data/position_trials_time.npy']);
        calibration = readJson([base_dir, date, '.calib']);
        screenRadiusMm = calibration.screen_diamter / 2;

        pulseNum = length(trials_time) - 1;
        VisStim = struct;
        VisStim.periods = [trials_time(1:pulseNum), trials_time(2:pulseNum+1)];
        VisStim.duration = VisStim.periods(:,2) - VisStim.periods(:,1);

        % RF angles run opposite to world XY; bearing uses world angles.
        zeroDeg = calibration.screen_center;
        hdWorldDeg = hdOffsetPix / pxPerDeg + zeroDeg;
        stimCenterDeg = [trials(1:pulseNum).Square_PositionX].';
        stimWidthDeg = [trials(1:pulseNum).Square_Size].';
        egoLeftDeg = -bearing(positionXYMm(:, 1), positionXYMm(:, 2), ...
            screenRadiusMm, hdWorldDeg, ...
            zeroDeg - (stimCenterDeg - 0.5 * stimWidthDeg));
        egoRightDeg = -bearing(positionXYMm(:, 1), positionXYMm(:, 2), ...
            screenRadiusMm, hdWorldDeg, ...
            zeroDeg - (stimCenterDeg + 0.5 * stimWidthDeg));
        % Midpoint and width of the transformed horizontal interval.
        egoWidthDeg = mod(egoRightDeg - egoLeftDeg, 360);
        egoDeg = egoLeftDeg + 0.5 * egoWidthDeg;
        VisStim.PosX = (egoDeg + screenCenterDeg) * pxPerDeg;
        VisStim.PosY = [trials(1:pulseNum).Square_PositionY].';
        VisStim.Lum = [trials(1:pulseNum).Square_Luminance].';

        SqDeg = trials(1).Square_Size;
        squareWidthPix = egoWidthDeg * pxPerDeg;
        xPositions = 0:(screenWidthPix - 1);
        yPositions = unique(VisStim.PosY);

        x_num = length(xPositions);
        y_num = length(yPositions);
        trialSpatialMask = RFmapping_trial_spatial_mask(VisStim, ...
            xPositions, yPositions, true, ...
            false, squareWidthPix, [], screenWidthPix, 1);
        if ~isFineResolution
            regularXNum = total_deg / SqDeg;
            pixelsPerRegularBin = screenWidthPix / regularXNum;
            trialSpatialMask = RFmapping_coarsen_trial_spatial_mask( ...
                trialSpatialMask, y_num, x_num, pixelsPerRegularBin);
            x_num = regularXNum;
            xPositionsForJson = -total_deg / 2 + SqDeg / 2 + ...
                (0:(regularXNum - 1)) * SqDeg;
        else
            xPositionsForJson = xPositions;
        end
        occupancyTimeSec = reshape(VisStim.duration.' * trialSpatialMask, ...
            y_num, x_num);

        for probe = probelist
            fprintf('===========================\n')
            fprintf('Probe%s\n', probe);

            kilosort_folder = [base_dir, 'kilosort/Probe', probe, '/kilosort', session, '/'];
            clusterKSLabelFile = [kilosort_folder, 'cluster_KSLabel.tsv'];
            spikeClustersFile = [kilosort_folder, 'spike_clusters.npy'];
            spikeTimesFile = [base_dir, 'data/probe', probe, '/adc_spike_time.npy'];
            save_dir = [base_dir, 'data/rfmapping/', unitSelectionFolder, '/', timeFolder, '/Probe', probe, '/'];

            labels = readtable(clusterKSLabelFile, 'FileType', 'text', 'Delimiter', '\t');
            spikeClusters = readNPY(spikeClustersFile);
            spikeTimes = readNPY(spikeTimesFile);

            goodUnits = labels.cluster_id(strcmp(labels.KSLabel, 'good'));

            unitPool = unique(spikeClusters);
            if onlyReadGoodUnits
                unitPool = intersect(unitPool, goodUnits);
            end

            unitNum = size(unitPool, 1);

            unitsSpikeCounts = zeros(unitNum, y_num, x_num, nbins);
            parfor k = 1:unitNum
                u = unitPool(k);
                s = spikeTimes(spikeClusters == u);
                trialSpikeCounts = RFmapping_trial_spike_counts(s, ...
                    VisStim.periods(:, 1), VSTimeWindow, nbins);
                spatialSpikeCounts = full( ...
                    trialSpatialMask.' * trialSpikeCounts);
                unitsSpikeCounts(k, :, :, :) = reshape(spatialSpikeCounts, ...
                    1, y_num, x_num, nbins);
                fprintf('done %d out of %d\n', k, unitNum);
            end

            % Rows x columns x units, shared by CSV and PDF.
            rfMaps = flip(permute(sum(unitsSpikeCounts, 4), [2 3 1]), 1);

            unitsSpikeCountsJson = struct;
            unitsSpikeCountsJson.unitsSpikeCounts = unitsSpikeCounts;
            unitsSpikeCountsJson.unitsSpikeCountsSize = size(unitsSpikeCounts);
            unitsSpikeCountsJson.unitPool = unitPool;
            unitsSpikeCountsJson.xPositions = xPositionsForJson;
            unitsSpikeCountsJson.yPositions = yPositions;
            unitsSpikeCountsJson.VSTimeWindow = VSTimeWindow;
            unitsSpikeCountsJson.timeWindowMs = VSTimeWindow * 1000;
            unitsSpikeCountsJson.timeBinWidthMs = timeBinWidthMs;
            unitsSpikeCountsJson.timeBinEdges = linspace(VSTimeWindow(1), VSTimeWindow(2), nbins + 1);
            unitsSpikeCountsJson.responseUnits = 'spike_count';
            unitsSpikeCountsJson.responseNormalization = 'none';
            unitsSpikeCountsJson.spikeCountDefinition = ...
                'each_qualifying_trial_contributes_once_per_final_spatial_bin';
            unitsSpikeCountsJson.occupancyTimeSec = occupancyTimeSec;
            unitsSpikeCountsJson.occupancyTimeSecSize = size(occupancyTimeSec);
            unitsSpikeCountsJson.occupancyTimeDefinition = ...
                'sum_of_qualifying_trial_durations_per_final_spatial_bin';

            % validate the data for json file output
            assert(length(xPositionsForJson) == size(unitsSpikeCounts, 3));
            assert(isequal(size(occupancyTimeSec), [y_num, x_num]));

            if exist(save_dir, 'dir') ~= 7
                mkdir(save_dir);
            end
            jsonText = jsonencode(unitsSpikeCountsJson);
            jsonFileName = [mapPrefix, '_unitsSpikeCounts_', sessionID, ...
                mapSuffix, fileExtension];
            fid = fopen(fullfile(save_dir, jsonFileName), 'w');
            fprintf(fid, '%s', jsonText);
            fclose(fid);

            csvFile = fullfile(save_dir, ...
                [mapPrefix, '_', sessionID, mapSuffix, '.csv']);
            SaveRfPatternCsv(rfMaps, unitPool, csvFile, total_deg, ...
                occupancyTimeSec);

            % Generate one RF-map PDF per unit.
            savePdfDir = [save_dir, mapPrefix, mapSuffix];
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
                fig = figure('Visible','off','Units','centimeters','Position',[23.336,4.3,figWidth,figHeight]);

                leftAx = axes('Parent',fig,'Units','centimeters', ...
                    'Position',[1.1,1.0 + (polarSize - plotHeight) / 2,leftWidth,plotHeight]);
                axes(leftAx);
                PlotColorMap(rf);
                leftAx.Toolbar.Visible = 'off';
                colormap gray;
                colorbar;
                if isFineResolution
                    axis tight;
                else
                    axis image;
                end
                title('ON onset RFmap');
                colorLimits = get(leftAx,'CLim');

                polarAx = axes('Parent',fig,'Units','centimeters','Position',[leftWidth+3.2,1.0,polarSize,polarSize]);
                polarAx.Toolbar.Visible = 'off';
                hold(polarAx,'on');
                thetaEdges = deg2rad(linspace(90 + total_deg/2, 90 - total_deg/2, rfCols + 1));
                rEdges = innerBlankRows:(innerBlankRows + rfRows);
                nArc = 16;
                for row = 1:rfRows
                    for col = 1:rfCols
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
                unitPdf = fullfile(savePdfDir, sprintf('%03d_unit_%d.pdf', k, u));
                exportgraphics(fig, unitPdf, 'ContentType', 'image');
                close(fig);
                fprintf('pdf done %d out of %d\n', k, unitNum);
            end
        end
    end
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
    T.response_units = repmat("spike_count_in_analysis_window", rowCount, 1);
    writetable(T, csvFile);
end
