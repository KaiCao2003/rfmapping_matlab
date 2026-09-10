function RFmapping_core(params)
    onlyReadGoodUnits = params.onlyReadGoodUnits;
    isBackgroundMoving = params.isBackgroundMoving;
    isAllocentricPixelBins = params.isAllocentricPixelBins;
    isRotation = params.isRotation;
    rotationOffsetSign = params.rotationOffsetSign;
    isFineResolution = params.isFineResolution;
    isUseRealCoordinate = params.isUseRealCoordinate;
    isVerticalBar = params.isVerticalBar;
    barBinWidthDeg = params.barBinWidthDeg;
    date = params.date;
    probelist = params.probelist;
    sessionList = params.sessionList;
    lum = params.lum;

    total_deg = params.total_deg;
    screenWidthPix = params.screenWidthPix;
    screenHeightPix = params.screenHeightPix;
    screenDeg = params.screenDeg;
    
    VSTimeWindow = params.VSTimeWindow;
    nbins = params.nbins;
    
    
    
    saveinJson = params.saveinjson;

    assert(~isVerticalBar || ...
        ~(isBackgroundMoving || isAllocentricPixelBins || isRotation), ...
        'Vertical-bar mapping requires regular screen coordinates.');
    assert(~isVerticalBar || ...
        (screenWidthPix == 960 && screenHeightPix == 240 && ...
        screenDeg == 360 && total_deg == screenDeg), ...
        'Vertical-bar mapping requires a 960 x 240 pixel, 360 degree screen.');

    
   if lum == 1
        lumName = 'ON';
        lumSuffix = '';
        barColor = 'white';
    elseif lum == 0
        lumName = 'OFF';
        lumSuffix = '_off';
        barColor = 'black';
    elseif lum == 0.5
        lumName = 'GRAY';
        lumSuffix = '_gray';
        barColor = 'gray';
    end
    
    %%%%%%%%%%%%%%%%%%%%%
    % Process something before enter analysis
    %%%%%%%%%%%%%%%%%%%%%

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

    % Extract stim timing


    for session_raw = sessionList
        session = ['_', session_raw];

        sessionID = [date, session];
        
        fprintf('===========================\n');
        fprintf('Working on session: %s\n', sessionID);

        base_dir = [params.base_dir, date, '/', sessionID, '/'];
        
        
        trials_data_mat = [base_dir, date, '.mat'];
        trials_mat_adc = [base_dir, 'data/on_list_times.npy'];

        % load([fbasename '_Trials.mat']);
        trials = load(trials_data_mat).trials;
        trials_time = readNPY(trials_mat_adc);
        barCoverage = [];
        if isVerticalBar
            barCoverage = RFmapping_vertical_bar_coverage(trials, trials_time, ...
                screenWidthPix, screenDeg, barBinWidthDeg, lum);

            %%%%%% CHANGE %%%%%%%
            assert(all(barCoverage.nativePixelTrialCount > 0), ...
                ['Vertical-bar %s analysis requires %s-bar trials that ' ...
                'cover every horizontal screen pixel.'], lumName, barColor);
        end
        if isRotation
            hd_trials = [base_dir, 'data/hd_trials_times.npy'];
            hdOffsetPix = readNPY(hd_trials);
        end
        
        for probe = probelist
            fprintf('===========================\n')
            fprintf('Probe%s\n', probe);

            kilosort_folder = [base_dir, 'kilosort/Probe', probe, '/kilosort', session, '/'];
            % kilosort_folder = [base_dir, 'pipeline/260701/Probe', probe, '/kilosort'];
            clusterKSLabelFile = [kilosort_folder, 'cluster_KSLabel.tsv'];
            clusterGroupFile = [kilosort_folder, 'cluster_group.tsv'];
            spikeClustersFile = [kilosort_folder, 'spike_clusters.npy'];
            spikeTimesFile = [base_dir, 'data/probe', probe, '/adc_spike_time.npy'];

            %%%%%% CHANGE %%%%%%%
            save_dir = [base_dir, 'data/rfmapping', lumSuffix, '/', unitSelectionFolder, '/', timeFolder, '/Probe', probe, '/'];
        
            labels = readtable(clusterKSLabelFile, 'FileType', 'text', 'Delimiter', '\t');
            spikeClusters = readNPY(spikeClustersFile);
            spikeTimes = readNPY(spikeTimesFile);
            
            goodUnits = labels.cluster_id(strcmp(labels.KSLabel, 'good'));
        
            % DetectExtInputOnset(fbasename,'digital',1,'RFmapStim'); % includes both opto and visual
        
            % load([fbasename '_Pulses_RFmapStim.mat']);
        
            pulseNum = length(trials_time) - 1;
            
        
            VisStim = [];
            VisStim.periods = zeros(pulseNum, 2);
            VisStim.duration = zeros(pulseNum, 1);
            VisStim.PosX = zeros(pulseNum, 1);
            VisStim.PosY = zeros(pulseNum, 1);
            VisStim.SquareSize = zeros(pulseNum, 1);
            VisStim.Lum = zeros(pulseNum, 1);
            
            VisStim.periods = [trials_time(1:pulseNum), trials_time(2:pulseNum+1)];
            VisStim.duration = VisStim.periods(:,2) - VisStim.periods(:,1);
        
            for i = 1:pulseNum
                if isBackgroundMoving
        %%%%%egocentric%%%%%
                    posXPix = (trials(i).Square_PositionX + screenCenterDeg) * pxPerDeg;
                    offsetPix = trials(i).BackgroundRotation_XOffset_Pix;
                    
                    VisStim.PosX(i) = mod(posXPix + rotationOffsetSign * offsetPix, screenWidthPix);
        %%%%%egocentric%%%%%
                elseif isRotation
                    posXPix = (trials(i).Square_PositionX + screenCenterDeg) * pxPerDeg;
                    offsetPix = hdOffsetPix(i);
                    
                    VisStim.PosX(i) = mod(posXPix + rotationOffsetSign * offsetPix, screenWidthPix);
                else
                    VisStim.PosX(i) = trials(i).Square_PositionX;
                end
        
                VisStim.PosY(i) = trials(i).Square_PositionY;
                VisStim.SquareSize(i) = trials(i).Square_Size;
                VisStim.Lum(i) = trials(i).Square_Luminance;
        
            end
        
            % a = VisStim.duration;
            % 1/(mean(a(a>0.1)) - mean(a(a<0.1)))
        
            % SetCurrentSession('basename', fbasename);
            % unit_pool = GetUnits;
            
            unitPool = unique(spikeClusters);
            if onlyReadGoodUnits
                unitPool = intersect(unique(spikeClusters), goodUnits);
            end
        
            unitNum = size(unitPool, 1);
            
        
            % elec = 1;
            % clu = load([fbasename '.clu.' num2str(elec)]);
            % clu = clu(2:end);
        
            xPositions = [];
            yPositions = [];
            if isVerticalBar
                SqDeg = barBinWidthDeg;
                xPositions = barCoverage.xPositionsDeg;
                yPositions = 0;
                squareWidthPix = [];
                squareWidthDeg = [];
                isPixelByPixelAnalysis = false;
            else
                SqDeg = VisStim.SquareSize(1);
                squareWidthPix = SqDeg * pxPerDeg;
                squareWidthDeg = SqDeg;
                isPixelByPixelAnalysis = isBackgroundMoving || isRotation || isAllocentricPixelBins;
                if isBackgroundMoving || isRotation
        %%%%%egocentric%%%%%
                    xPositions = 0:(screenWidthPix - 1);
                    yPositions = unique(VisStim.PosY);
                elseif isAllocentricPixelBins
                    allocentricBinNum = round(total_deg * pxPerDeg);
                    xPositions = -total_deg / 2 + (0:(allocentricBinNum - 1)) / pxPerDeg;
                    yPositions = unique(VisStim.PosY);
                else
                    actualXPositions = unique(VisStim.PosX).';
                    actualYPositions = unique(VisStim.PosY).';
                    if isUseRealCoordinate
                        xPositions = actualXPositions;
                        yPositions = actualYPositions;
                    else
                        x_num = length(actualXPositions);
                        y_num = length(actualYPositions);
                        xPositions = -(x_num - 1) / 2 * SqDeg + (0:x_num - 1) * SqDeg;
                        yPositions = -(y_num - 1) / 2 * SqDeg + (0:y_num - 1) * SqDeg;
                    end
                end
            end

            x_num = length(xPositions);
            y_num = length(yPositions);
            if isVerticalBar
                %%%%%% CHANGE %%%%%%%
                trialSpatialMask = RFmapping_coarsen_trial_spatial_mask( ...
                    barCoverage.trialPixelCoverage, 1, screenWidthPix, ...
                    barCoverage.pixelsPerBin);

                xPositionsForJson = xPositions;
            else
                %%%%%% CHANGE %%%%%%%
                trialSpatialMask = RFmapping_trial_spatial_mask(VisStim, ...
                    xPositions, yPositions, isBackgroundMoving || isRotation, ...
                    isAllocentricPixelBins, squareWidthPix, squareWidthDeg, ...
                    screenWidthPix, lum);

                if isPixelByPixelAnalysis && ~isFineResolution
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
            end
            occupancyTimeSec = reshape(VisStim.duration.' * trialSpatialMask, ...
                y_num, x_num);

            RFmap = cell(unitNum, 1);
            parfor k = 1:unitNum
                u = unitPool(k);
                s = spikeTimes(spikeClusters == u);
                trialSpikeCounts = RFmapping_trial_spike_counts(s, ...
                    VisStim.periods(:, 1), VSTimeWindow, nbins);
                spatialSpikeCounts = full( ...
                    trialSpatialMask.' * trialSpikeCounts);
                unitRF = [];

                %%%%%% CHANGE %%%%%%%
                unitRF.(lumName).OnSet = reshape(spatialSpikeCounts, ...
                    y_num, x_num, nbins);
                RFmap{k} = unitRF;
                fprintf('done %d out of %d\n', k, unitNum);
            end

            unitsSpikeCounts = zeros(unitNum, y_num, x_num, nbins);

            for k = 1:unitNum
                unitsSpikeCounts(k, :, :, :) = RFmap{k}.(lumName).OnSet;
            end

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
            unitsSpikeCountsJson.isVerticalBar = isVerticalBar;
            unitsSpikeCountsJson.responseUnits = 'spike_count';
            unitsSpikeCountsJson.responseNormalization = 'none';
            unitsSpikeCountsJson.spikeCountDefinition = ...
                'each_qualifying_trial_contributes_once_per_final_spatial_bin';
            unitsSpikeCountsJson.occupancyTimeSec = occupancyTimeSec;
            unitsSpikeCountsJson.occupancyTimeSecSize = size(occupancyTimeSec);
            unitsSpikeCountsJson.occupancyTimeDefinition = ...
                'sum_of_qualifying_trial_durations_per_final_spatial_bin';
            if isVerticalBar
                unitsSpikeCountsJson.stimulusGeometry = 'vertical_bar_full_height';
                unitsSpikeCountsJson.eventDefinition = ...
                    ['trial_onset_for_each_covering_', barColor, '_bar'];
                unitsSpikeCountsJson.pixelTimingSource = ...
                    'on_list_times_trial_onsets_selected_by_renderer_footprint';
                unitsSpikeCountsJson.spatialAggregation = ...
                    'binary_final_bin_trial_coverage';
                unitsSpikeCountsJson.barWidthHandling = 'pooled';
                unitsSpikeCountsJson.mapInterpretation = ...
                    'coverage_conditioned_not_deconvolved';
                unitsSpikeCountsJson.barBinWidthDeg = barCoverage.binWidthDeg;
                unitsSpikeCountsJson.pixelsPerBarBin = barCoverage.pixelsPerBin;
                unitsSpikeCountsJson.nativePixelWidthDeg = screenDeg / screenWidthPix;
                unitsSpikeCountsJson.barWidthsDeg = barCoverage.barWidthsDeg;
                unitsSpikeCountsJson.barWidthsPix = barCoverage.barWidthsPix;
                unitsSpikeCountsJson.barWidthTrialCount = ...
                    barCoverage.barWidthTrialCount;
                unitsSpikeCountsJson.barHeightPix = screenHeightPix;
                unitsSpikeCountsJson.screenSizePix = [screenWidthPix, screenHeightPix];
                unitsSpikeCountsJson.screenWidthDeg = screenDeg;
                unitsSpikeCountsJson.nativePixelTrialCount = ...
                    barCoverage.nativePixelTrialCount;
                unitsSpikeCountsJson.nativePixelExposureSec = ...
                    barCoverage.nativePixelExposureSec;
                unitsSpikeCountsJson.nativePixelExposureDefinition = ...
                    'sum_of_qualifying_trial_durations';
                countByBin = permute(reshape( ...
                    barCoverage.nativePixelTrialCount, ...
                    barCoverage.pixelsPerBin, []), [2 1]);
                exposureByBin = permute(reshape( ...
                    barCoverage.nativePixelExposureSec, ...
                    barCoverage.pixelsPerBin, []), [2 1]);
                unitsSpikeCountsJson.meanNativePixelTrialCountByBin = ...
                    reshape(mean(countByBin, 2), 1, []);
                unitsSpikeCountsJson.nativePixelTrialCountRangeByBin = ...
                    [min(countByBin, [], 2), max(countByBin, [], 2)];
                unitsSpikeCountsJson.meanNativePixelExposureSecByBin = ...
                    reshape(mean(exposureByBin, 2), 1, []);
                unitsSpikeCountsJson.nativePixelExposureSecRangeByBin = ...
                    [min(exposureByBin, [], 2), max(exposureByBin, [], 2)];
            end
            
            % validate the data for json file output
            assert(length(xPositionsForJson) == size(unitsSpikeCounts, 3));
            assert(isequal(size(occupancyTimeSec), [y_num, x_num]));

            if exist(save_dir, 'dir') ~= 7
                mkdir(save_dir);
            end
            jsonText = jsonencode(unitsSpikeCountsJson);
            if isVerticalBar
                jsonFileName = sprintf( ...
                    'regular_unitsSpikeCounts_%s_vertical_bar_pooled_bin%gdeg%s%s', ...
                    sessionID, barBinWidthDeg, lumSuffix, fileExtension);
            elseif isBackgroundMoving
                if isFineResolution
                    jsonFileName = ['egocentric_unitsSpikeCounts_', sessionID, lumSuffix, fileExtension];
                else
                    jsonFileName = ['egocentric_30_unitsSpikeCounts_', sessionID, lumSuffix, fileExtension];
                end
            elseif isRotation
                if isFineResolution
                    jsonFileName = ['rotation_unitsSpikeCounts_', sessionID, lumSuffix, fileExtension];
                else
                    jsonFileName = ['rotation_30_unitsSpikeCounts_', sessionID, lumSuffix, fileExtension];
                end
            elseif isAllocentricPixelBins
                if isFineResolution
                    jsonFileName = ['allocentric_pixelbins_unitsSpikeCounts_', sessionID, lumSuffix, fileExtension];
                else
                    jsonFileName = ['allocentric_pixelbins_30_unitsSpikeCounts_', sessionID, lumSuffix, fileExtension];
                end
            else
                jsonFileName = ['regular_unitsSpikeCounts_', sessionID, lumSuffix, fileExtension];
            end
            fid = fopen(fullfile(save_dir, jsonFileName), 'w');
            fprintf(fid, '%s', jsonText);
            fclose(fid);

        
            if ~isVerticalBar && ~isBackgroundMoving && ~isRotation && ...
                    ~isAllocentricPixelBins && ~isUseRealCoordinate
                totalResponse = 0;
                for k = 1:unitNum
                    totalResponse = totalResponse + sum(RFmap{k}.(lumName).OnSet(:));
                end
                if totalResponse == 0
                    fprintf('Suggest use the real y instead of precalculated due to the change of y axis by ptb\n');
                end
            end

        %%%%%egocentric%%%%%
            SaveRfPatternCsv(RFmap, unitPool, save_dir, total_deg, date, sessionID, ...
                isBackgroundMoving, isRotation, isAllocentricPixelBins && ~isBackgroundMoving, ...
                isFineResolution, isVerticalBar, barBinWidthDeg, barCoverage, ...
                screenWidthPix, screenHeightPix, occupancyTimeSec, ...
                lumName, lumSuffix, barColor);
        %%%%%egocentric%%%%%
        
        
           % Gen PDF from here
            if isVerticalBar
                savePdfDir = sprintf('%sregular_vertical_bar_pooled_bin%gdeg', ...
                    save_dir, barBinWidthDeg);
            elseif isBackgroundMoving
        %%%%%egocentric%%%%%
                if isFineResolution
                    savePdfDir = [save_dir, 'egocentric'];
                else
                    savePdfDir = [save_dir, 'egocentric_30'];
                end
        %%%%%egocentric%%%%%
            elseif isRotation
                if isFineResolution
                    savePdfDir = [save_dir, 'rotation'];
                else
                    savePdfDir = [save_dir, 'rotation_30'];
                end
            elseif isAllocentricPixelBins
                if isFineResolution
                    savePdfDir = [save_dir, 'allocentric_pixelbins'];
                else
                    savePdfDir = [save_dir, 'allocentric_pixelbins_30'];
                end
            else
                savePdfDir = [save_dir, 'regular'];
            end
            if exist(savePdfDir, 'dir') ~= 7
                mkdir(savePdfDir);
            end

            parfor k = 1:unitNum

                u = unitPool(k);
                rf = flipud(sum(RFmap{k}.(lumName).OnSet, 3));
                [rfRows, rfCols] = size(rf);
                if isVerticalBar || (isPixelByPixelAnalysis && isFineResolution)
        %%%%%egocentric%%%%%
                    plotHeight = 3;
                    leftWidth = 16;
                    innerBlankRows = 4;
                    polarPadRows = 1;
                    polarPlotRadius = innerBlankRows + rfRows + polarPadRows;
                    polarSize = 9;
                    figHeight = polarSize + 2.8;
                    figWidth = leftWidth + polarSize + 4.5;
        %%%%%egocentric%%%%%
                else
                    plotHeight = 8;
                    innerBlankRows = 4;
                    binSize = plotHeight / rfRows;
                    leftWidth = plotHeight * rfCols / rfRows;
                    polarPadRows = 1;
                    polarPlotRadius = innerBlankRows + rfRows + polarPadRows;
                    polarSize = 2 * polarPlotRadius * binSize;
                    figHeight = polarSize + 2.8;
                    figWidth = leftWidth + polarSize + 4.5;
                end
                fig = figure('Visible','off','Units','centimeters','Position',[23.336,4.3,figWidth,figHeight]);
        
                leftAx = axes('Parent',fig,'Units','centimeters', ...
                    'Position',[1.1,1.0 + (polarSize - plotHeight) / 2,leftWidth,plotHeight]);
                axes(leftAx);
                PlotColorMap(rf);
                leftAx.Toolbar.Visible = 'off';
                colormap gray;
                colorbar;
                if isVerticalBar || (isPixelByPixelAnalysis && isFineResolution)
        %%%%%egocentric%%%%%
                    axis tight;
        %%%%%egocentric%%%%%
                else
                    axis image;
                end
                if isVerticalBar
                    title(['Bar ', lumName, ' trial-onset RFmap (spike count)']);
                else
                    title([lumName, ' onset RFmap']);
                end
                colorLimits = get(leftAx,'CLim');
        
                polarAx = axes('Parent',fig,'Units','centimeters','Position',[leftWidth+3.2,1.0,polarSize,polarSize]);
                polarAx.Toolbar.Visible = 'off';
                hold(polarAx,'on');
                thetaEdges = deg2rad(linspace(90 + total_deg/2, 90 - total_deg/2, rfCols + 1));
                rEdges = innerBlankRows:(innerBlankRows + rfRows);
                outerRadius = innerBlankRows + rfRows;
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
        
                if isVerticalBar
                    sgtitle(sprintf('Unit %d | pooled vertical bars | %g deg bins', ...
                        u, barBinWidthDeg));
                else
                    sgtitle(sprintf('Unit %d', u));
                end
                unitPdf = fullfile(savePdfDir, sprintf('%03d_unit_%d%s.pdf', k, u, lumSuffix));
                exportgraphics(fig, unitPdf, 'ContentType', 'image');
                close(fig);
                fprintf('pdf done %d out of %d\n', k, unitNum);
            end
        end
    end
end


% Build the csv file for python

function SaveRfPatternCsv(RFmap, unitPool, save_dir, total_deg, date, sessionID, ...
        isBackgroundMoving, isRotation, isAllocentricPixelBins, isFineResolution, ...
        isVerticalBar, barBinWidthDeg, barCoverage, screenWidthPix, screenHeightPix, ...
        occupancyTimeSec, lumName, lumSuffix, barColor)
    
    if isVerticalBar
        csvFile = fullfile(save_dir, sprintf( ...
            'regular_%s_vertical_bar_pooled_bin%gdeg%s.csv', ...
            sessionID, barBinWidthDeg, lumSuffix));
    elseif isBackgroundMoving
        if isFineResolution
            csvFile = fullfile(save_dir, ['egocentric_', sessionID, lumSuffix, '.csv']);
        else
            csvFile = fullfile(save_dir, ['egocentric_30_', sessionID, lumSuffix, '.csv']);
        end
    elseif isRotation
        if isFineResolution
            csvFile = fullfile(save_dir, ['rotation_', sessionID, lumSuffix, '.csv']);
        else
            csvFile = fullfile(save_dir, ['rotation_30_', sessionID, lumSuffix, '.csv']);
        end
    elseif isAllocentricPixelBins
        if isFineResolution
            csvFile = fullfile(save_dir, ['allocentric_pixelbins_', sessionID, lumSuffix, '.csv']);
        else
            csvFile = fullfile(save_dir, ['allocentric_pixelbins_30_', sessionID, lumSuffix, '.csv']);
        end
    else
        csvFile = fullfile(save_dir, ['regular_', sessionID, lumSuffix, '.csv']);
    end
    csvDir = fileparts(csvFile);
    if exist(csvDir, 'dir') ~= 7
        mkdir(csvDir);
    end

    innerBlankRows = 4;
    polarPadRows = 1;
    unitNum = length(unitPool);
    sampleRf = flipud(sum(RFmap{1}.(lumName).OnSet, 3));
    occupancyMap = flipud(occupancyTimeSec);
    [rfRows, rfCols] = size(sampleRf);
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
        rf = flipud(sum(RFmap{k}.(lumName).OnSet, 3));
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
    if isVerticalBar
        countByBin = permute(reshape(barCoverage.nativePixelTrialCount, ...
            barCoverage.pixelsPerBin, []), [2 1]);
        exposureByBin = permute(reshape(barCoverage.nativePixelExposureSec, ...
            barCoverage.pixelsPerBin, []), [2 1]);
        T.event_definition = repmat( ...
            "trial_onset_for_each_covering_" + barColor + "_bar", rowCount, 1);
        T.bar_width_handling = repmat("pooled", rowCount, 1);
        T.pooled_bar_widths_deg = repmat( ...
            string(mat2str(barCoverage.barWidthsDeg)), rowCount, 1);
        T.pooled_bar_widths_pix = repmat( ...
            string(mat2str(barCoverage.barWidthsPix)), rowCount, 1);
        T.pooled_bar_width_trial_counts = repmat( ...
            string(mat2str(barCoverage.barWidthTrialCount)), rowCount, 1);
        T.bar_bin_width_deg = barBinWidthDeg * ones(rowCount, 1);
        T.bar_height_pix = screenHeightPix * ones(rowCount, 1);
        T.screen_width_pix = screenWidthPix * ones(rowCount, 1);
        T.screen_height_pix = screenHeightPix * ones(rowCount, 1);
        T.mean_native_pixel_trial_count = repmat( ...
            mean(countByBin, 2), unitNum * rfRows, 1);
        T.min_native_pixel_trial_count = repmat( ...
            min(countByBin, [], 2), unitNum * rfRows, 1);
        T.max_native_pixel_trial_count = repmat( ...
            max(countByBin, [], 2), unitNum * rfRows, 1);
        T.mean_native_pixel_exposure_sec = repmat( ...
            mean(exposureByBin, 2), unitNum * rfRows, 1);
    end
%%%%%egocentric%%%%%
    if exist(csvFile, 'file') == 2
        delete(csvFile);
    end
%%%%%egocentric%%%%%
    writetable(T, csvFile);
end
