function rfmapping_core_fm_bar(params)
%RFMAPPING_CORE_FM_BAR One-dimensional free-moving head-centric bar RF analysis.
%
% The caller supplies every session path explicitly.  The output keeps the
% JSON .rfmap contract used by RFmapping with isVerticalBar set true.

    validateParameters(params);
    calibrationText = fileread(params.calibPath);
    calibration = jsondecode(calibrationText);
    geometry = validateCalibration(calibration);

    [motiveFrame, motiveRotationZDeg, motivePositionXYMm] = readMotiveRigidBody( ...
        params.motiveCsvPath, params.rigidBodyName);
    cameraFrameTimeSec = double(readNPY(params.cameraFrameTimesPath));
    cameraFrameTimeSec = cameraFrameTimeSec(:);
    assert(all(isfinite(cameraFrameTimeSec)) && ...
        all(diff(cameraFrameTimeSec) > 0), ...
        'camera_frame_times.npy must contain finite, strictly increasing times.');
    assert(numel(cameraFrameTimeSec) == numel(motiveFrame), ...
        'camera_frame_times.npy must exactly match the Motive CSV frame count.');

    trialData = load(params.stimulusMatPath, 'trials');
    trials = trialData.trials;
    validateBarTrials(trials);
    trialBoundarySec = double(readNPY(params.onListTimesPath));
    trialBoundarySec = trialBoundarySec(:);
    assert(numel(trialBoundarySec) == numel(trials) + 1, ...
        'on_list_times.npy must contain one more boundary than the number of stimulus trials.');
    assert(all(diff(trialBoundarySec) > 0), 'Trial boundaries must be strictly increasing.');

    assert(params.barBinWidthDeg == 3, ...
        'FM bar output must use the RFmapping vertical-bar bin width of 3 degrees.');
    azimuthEdgesDeg = -180:params.barBinWidthDeg:180;
    azimuthCentersDeg = (azimuthEdgesDeg(1:end-1) + azimuthEdgesDeg(2:end)) / 2;

    timeSpanSec = diff(params.VSTimeWindow);
    timeBinCountExact = timeSpanSec / params.timeBinSec;
    assert(abs(timeBinCountExact - round(timeBinCountExact)) < 1e-12, ...
        'VSTimeWindow must contain an integer number of timeBinSec bins.');
    timeBinCount = round(timeBinCountExact);
    timeEdgesSec = params.VSTimeWindow(1) + (0:timeBinCount) * params.timeBinSec;

    [trialExposure, trialQa] = buildTrialExposure( ...
        trials, trialBoundarySec, cameraFrameTimeSec, motiveRotationZDeg, ...
        motivePositionXYMm, geometry, azimuthEdgesDeg);

    spikeTimesSec = double(readNPY(params.spikeTimePath));
    spikeTimesSec = spikeTimesSec(:);
    spikeClusters = double(readNPY(params.spikeClusterPath));
    spikeClusters = spikeClusters(:);
    assert(numel(spikeTimesSec) == numel(spikeClusters), ...
        'Spike-time and spike-cluster arrays must have equal lengths.');
    unitPool = readGoodUnits(params.clusterInfoPath, spikeClusters);

    writeRfmap(params, calibration, trialBoundarySec, trials, ...
        trialExposure, trialQa, unitPool, spikeTimesSec, spikeClusters, ...
        azimuthCentersDeg, timeEdgesSec);
end

function validateBarTrials(trials)
    requiredFields = {'Square_Size', 'Square_PositionX', ...
        'Square_PositionY', 'Square_Luminance'};
    for fieldIndex = 1:numel(requiredFields)
        assert(isfield(trials, requiredFields{fieldIndex}), ...
            'Stimulus trials are missing %s.', requiredFields{fieldIndex});
    end
    barWidthDeg = double([trials.Square_Size]);
    barCenterXDeg = double([trials.Square_PositionX]);
    barCenterYDeg = double([trials.Square_PositionY]);
    assert(all(ismember(barWidthDeg, [3 6 9 12])), ...
        'Square_Size must contain only the bar widths 3, 6, 9, or 12 degrees.');
    assert(all(ismember(barCenterXDeg, -174:12:174)), ...
        'Square_PositionX must use the 30 centers -174:12:174 degrees.');
    assert(all(barCenterYDeg == 0), ...
        'Square_PositionY must be 0 for the full-height bar stimulus.');
end

function validateParameters(params)
    requiredFields = { ...
        'calibPath', 'motiveCsvPath', 'cameraFrameTimesPath', 'onListTimesPath', ...
        'stimulusMatPath', 'spikeTimePath', 'spikeClusterPath', ...
        'clusterInfoPath', 'rfmapOutputPath', 'VSTimeWindow', 'timeBinSec', ...
        'barBinWidthDeg', 'rigidBodyName'};
    for fieldIndex = 1:numel(requiredFields)
        assert(isfield(params, requiredFields{fieldIndex}), ...
            'Missing required parameter: %s', requiredFields{fieldIndex});
    end
    inputPaths = {params.calibPath, params.motiveCsvPath, ...
        params.cameraFrameTimesPath, ...
        params.onListTimesPath, params.stimulusMatPath, params.spikeTimePath, ...
        params.spikeClusterPath, params.clusterInfoPath};
    for pathIndex = 1:numel(inputPaths)
        assert(exist(inputPaths{pathIndex}, 'file') == 2, ...
            'Required input file does not exist: %s', inputPaths{pathIndex});
    end

    assert(isequal(size(params.VSTimeWindow), [1 2]), ...
        'VSTimeWindow must be a two-element row vector.');
    assert(params.VSTimeWindow(2) > params.VSTimeWindow(1), ...
        'VSTimeWindow must be increasing.');
    assert(params.timeBinSec > 0, 'timeBinSec must be positive.');
end

function geometry = validateCalibration(calibration)
    bottomCenterMm = double(calibration.screen_bottom_center(:));
    topCenterMm = double(calibration.screen_top_center(:));
    eyeOffsetLocalMm = double(calibration.hp_to_eye_center(:));
    axisUnit = double([calibration.axis.x; calibration.axis.y; calibration.axis.z]);
    assert(numel(bottomCenterMm) == 3 && numel(topCenterMm) == 3, ...
        'screen_bottom_center and screen_top_center must contain XYZ coordinates.');
    assert(numel(eyeOffsetLocalMm) == 3, ...
        'hp_to_eye_center must contain XYZ coordinates.');
    assert(isequal(axisUnit, [0; 0; 1]), ...
        'The one-dimensional FM bar analysis requires a world +Z screen axis.');
    assert(isequal(bottomCenterMm(1:2), topCenterMm(1:2)), ...
        'Screen top and bottom centers must share the same XY coordinates.');
    assert(double(calibration.screen_diamter) > 0, ...
        'screen_diamter must be positive.');

    geometry.screenCenterXYMm = bottomCenterMm(1:2);
    geometry.screenRadiusMm = double(calibration.screen_diamter) / 2;
    geometry.screenCenterRad = deg2rad(double(calibration.screen_center));
    geometry.eyeOffsetLocalXYMm = eyeOffsetLocalMm(1:2);
end

function [frame, rotationZDeg, positionXYMm] = readMotiveRigidBody(csvPath, rigidBodyName)
    fileId = fopen(csvPath, 'r');
    assert(fileId >= 0, 'Could not open the Motive CSV.');
    cleanup = onCleanup(@() fclose(fileId));
    header = cell(8, 1);
    for rowIndex = 1:8
        header{rowIndex} = fgetl(fileId);
        assert(ischar(header{rowIndex}), 'Motive CSV must contain its standard eight-row header.');
    end
    clear cleanup
    assert(contains(header{1}, 'Rotation Type,XYZ'), ...
        'Motive CSV Rotation Type must be XYZ.');
    assert(contains(header{1}, 'Length Units,Millimeters'), ...
        'Motive CSV positions must be exported in millimetres.');
    assert(contains(header{1}, 'Coordinate Space,Global'), ...
        'Motive CSV positions and rotations must be exported in Global coordinates.');
    nameHeader = strsplit(header{4}, ',', 'CollapseDelimiters', false);
    measurementHeader = strsplit(header{7}, ',', 'CollapseDelimiters', false);
    axisHeader = strsplit(header{8}, ',', 'CollapseDelimiters', false);
    assert(numel(nameHeader) == numel(measurementHeader) && ...
        numel(nameHeader) == numel(axisHeader), ...
        'Motive CSV data headers must have equal column counts.');
    rotationZColumn = motiveColumn(nameHeader, measurementHeader, ...
        axisHeader, rigidBodyName, 'Rotation', 'Z');
    positionXColumn = motiveColumn(nameHeader, measurementHeader, ...
        axisHeader, rigidBodyName, 'Position', 'X');
    positionYColumn = motiveColumn(nameHeader, measurementHeader, ...
        axisHeader, rigidBodyName, 'Position', 'Y');

    numeric = readmatrix(csvPath, 'NumHeaderLines', 8);
    assert(size(numeric, 2) == numel(nameHeader), ...
        'Motive CSV numeric and header column counts must match.');
    frame = numeric(:, 1);
    rotationZDeg = numeric(:, rotationZColumn);
    positionXYMm = numeric(:, [positionXColumn, positionYColumn]);
    assert(all(isfinite(frame)) && all(frame == round(frame)), ...
        'Motive frame numbers must be finite integers.');
    assert(all(diff(frame) == 1), 'Motive CSV frames must be consecutive.');
end

function column = motiveColumn(nameHeader, measurementHeader, ...
        axisHeader, rigidBodyName, measurementName, axisName)
    column = find(strcmp(nameHeader, char(rigidBodyName)) & ...
        strcmp(measurementHeader, measurementName) & ...
        strcmp(axisHeader, axisName));
    assert(isscalar(column), ...
        'Motive CSV must contain one %s %s column for rigid body %s.', ...
        measurementName, axisName, char(rigidBodyName));
end

function [exposure, qa] = buildTrialExposure(trials, trialBoundarySec, ...
        cameraFrameTimeSec, rotationZDeg, positionXYMm, geometry, azimuthEdgesDeg)
    trialCount = numel(trials);
    frameCount = numel(cameraFrameTimeSec);
    azimuthBinCount = numel(azimuthEdgesDeg) - 1;

    frameStepSec = median(diff(cameraFrameTimeSec));
    frameSupportStartSec = cameraFrameTimeSec;
    frameSupportEndSec = [cameraFrameTimeSec(2:end); cameraFrameTimeSec(end) + frameStepSec];

    trialIndexCell = cell(trialCount, 1);
    pixelIndexCell = cell(trialCount, 1);
    exposureCell = cell(trialCount, 1);
    qa.analysisIncluded = double([trials.Square_Luminance].') == 1;
    qa.validTrackingDurationSec = zeros(trialCount, 1);
    qa.valid = false(trialCount, 1);
    qa.nearestScreenDistanceMeanMm = nan(trialCount, 1);
    qa.nearestScreenDistanceMinMm = nan(trialCount, 1);
    qa.nearestScreenDistanceMaxMm = nan(trialCount, 1);
    qa.stimulusDistanceMeanMm = nan(trialCount, 1);
    qa.stimulusDistanceMinMm = nan(trialCount, 1);
    qa.stimulusDistanceMaxMm = nan(trialCount, 1);

    frameCursor = 1;
    for trialIndex = 1:trialCount
        trialStartSec = trialBoundarySec(trialIndex);
        trialEndSec = trialBoundarySec(trialIndex + 1);
        while frameCursor <= frameCount && frameSupportEndSec(frameCursor) <= trialStartSec
            frameCursor = frameCursor + 1;
        end

        barWorldXYMm = barWorldPositionXY(trials(trialIndex), geometry);
        localPixelIndex = zeros(0, 1);
        localExposureSec = zeros(0, 1);
        nearestDistance = zeros(0, 1);
        stimulusDistance = zeros(0, 1);
        distanceWeightSec = zeros(0, 1);

        frameIndex = frameCursor;
        while frameIndex <= frameCount && frameSupportStartSec(frameIndex) < trialEndSec
            overlapSec = min(trialEndSec, frameSupportEndSec(frameIndex)) - ...
                max(trialStartSec, frameSupportStartSec(frameIndex));
            poseIsValid = all(isfinite(positionXYMm(frameIndex, :))) && ...
                isfinite(rotationZDeg(frameIndex));
            if overlapSec > 0 && poseIsValid
                qa.validTrackingDurationSec(trialIndex) = ...
                    qa.validTrackingDurationSec(trialIndex) + overlapSec;
                eyeXYMm = eyeWorldPositionXY(positionXYMm(frameIndex, :).', ...
                    rotationZDeg(frameIndex), geometry.eyeOffsetLocalXYMm);
                nearestDistance(end + 1, 1) = ...
                    nearestCylinderDistance(eyeXYMm, geometry); %#ok<AGROW>
                distanceWeightSec(end + 1, 1) = overlapSec; %#ok<AGROW>
                stimulusDistance(end + 1, 1) = ...
                    norm(barWorldXYMm - eyeXYMm); %#ok<AGROW>

                if qa.analysisIncluded(trialIndex)
                    barPositionDeg = headCentricBarPositionDeg( ...
                        barWorldXYMm, eyeXYMm, rotationZDeg(frameIndex));
                    azimuthIndex = discretize(barPositionDeg, azimuthEdgesDeg);
                    localPixelIndex(end + 1, 1) = azimuthIndex; %#ok<AGROW>
                    localExposureSec(end + 1, 1) = overlapSec; %#ok<AGROW>
                end
            end
            frameIndex = frameIndex + 1;
        end

        qa.valid(trialIndex) = qa.validTrackingDurationSec(trialIndex) > 0;
        if ~isempty(localPixelIndex)
            [uniquePixelIndex, ~, groupIndex] = unique(localPixelIndex);
            summedExposureSec = accumarray(groupIndex, localExposureSec);
            trialIndexCell{trialIndex} = trialIndex * ones(numel(uniquePixelIndex), 1);
            pixelIndexCell{trialIndex} = uniquePixelIndex;
            exposureCell{trialIndex} = summedExposureSec;
        end
        if ~isempty(distanceWeightSec)
            qa.nearestScreenDistanceMeanMm(trialIndex) = ...
                sum(nearestDistance .* distanceWeightSec) / sum(distanceWeightSec);
            qa.nearestScreenDistanceMinMm(trialIndex) = min(nearestDistance);
            qa.nearestScreenDistanceMaxMm(trialIndex) = max(nearestDistance);
            qa.stimulusDistanceMeanMm(trialIndex) = ...
                sum(stimulusDistance .* distanceWeightSec) / sum(distanceWeightSec);
            qa.stimulusDistanceMinMm(trialIndex) = min(stimulusDistance);
            qa.stimulusDistanceMaxMm(trialIndex) = max(stimulusDistance);
        end
    end

    trialIndex = vertcat(trialIndexCell{:});
    pixelIndex = vertcat(pixelIndexCell{:});
    valueSec = vertcat(exposureCell{:});
    exposure.matrix = sparse(trialIndex, pixelIndex, valueSec, ...
        trialCount, azimuthBinCount);
    exposure.trialIndex = trialIndex;
    exposure.pixelIndex = pixelIndex;
    exposure.valueSec = valueSec;
    exposure.sumSec = full(sum(exposure.matrix, 1)).';
    squaredSum = full(sum(exposure.matrix .^ 2, 1)).';
    exposure.effectiveTrialCount = zeros(azimuthBinCount, 1);
    hasExposure = squaredSum > 0;
    exposure.effectiveTrialCount(hasExposure) = ...
        exposure.sumSec(hasExposure) .^ 2 ./ squaredSum(hasExposure);
end

function barWorldXYMm = barWorldPositionXY(trial, geometry)
    screenAngleRad = geometry.screenCenterRad + ...
        deg2rad(double(trial.Square_PositionX));
    barWorldXYMm = geometry.screenCenterXYMm + geometry.screenRadiusMm * ...
        [cos(screenAngleRad); sin(screenAngleRad)];
end

function eyeXYMm = eyeWorldPositionXY(headPositionXYMm, rotationZDeg, ...
        eyeOffsetLocalXYMm)
    angleRad = deg2rad(rotationZDeg);
    rotation = [cos(angleRad), -sin(angleRad); ...
        sin(angleRad), cos(angleRad)];
    eyeXYMm = headPositionXYMm + rotation * eyeOffsetLocalXYMm;
end

function barPositionDeg = headCentricBarPositionDeg(barWorldXYMm, eyeXYMm, ...
        rotationZDeg)
    barBearingDeg = rad2deg(atan2( ...
        barWorldXYMm(2) - eyeXYMm(2), barWorldXYMm(1) - eyeXYMm(1)));
    barPositionDeg = mod(barBearingDeg - rotationZDeg + 180, 360) - 180;
end

function distanceMm = nearestCylinderDistance(eyeXYMm, geometry)
    distanceMm = geometry.screenRadiusMm - ...
        norm(eyeXYMm - geometry.screenCenterXYMm);
end

function unitPool = readGoodUnits(clusterInfoPath, spikeClusters)
    labels = readtable(clusterInfoPath, 'FileType', 'text', 'Delimiter', '\t');
    assert(ismember('cluster_id', labels.Properties.VariableNames), ...
        'clusterInfoPath must contain cluster_id.');
    assert(ismember('KSLabel', labels.Properties.VariableNames), ...
        'clusterInfoPath must contain KSLabel.');
    goodUnitIds = double(labels.cluster_id(strcmp(string(labels.KSLabel), "good")));
    unitPool = intersect(unique(spikeClusters), goodUnitIds);
    unitPool = unitPool(:);
    assert(~isempty(unitPool), 'No good units with spikes were found.');
end

function writeRfmap(params, calibration, trialBoundarySec, trials, ...
        exposure, qa, unitPool, spikeTimesSec, spikeClusters, xPositions, ...
        timeEdgesSec)
    outputDirectory = fileparts(params.rfmapOutputPath);
    if exist(outputDirectory, 'dir') ~= 7
        mkdir(outputDirectory);
    end

    unitCount = numel(unitPool);
    xBinCount = numel(xPositions);
    timeBinCount = numel(timeEdgesSec) - 1;
    trialSpatialMask = exposure.matrix > 0;
    trialDurationSec = diff(trialBoundarySec);
    occupancyTimeSec = full(trialDurationSec.' * trialSpatialMask);
    unitsSpikeCounts = zeros(unitCount, 1, xBinCount, timeBinCount);
    for unitIndex = 1:unitCount
        unitId = unitPool(unitIndex);
        unitSpikeSec = sort(spikeTimesSec(spikeClusters == unitId));
        trialSpikeCount = trialAlignedSpikeCounts( ...
            unitSpikeSec, trialBoundarySec(1:end-1), timeEdgesSec);
        spatialSpikeCount = full(trialSpatialMask.' * trialSpikeCount);
        unitsSpikeCounts(unitIndex, 1, :, :) = reshape( ...
            spatialSpikeCount, [1, 1, xBinCount, timeBinCount]);
        fprintf('FM RF unit %d (%d/%d) complete\n', unitId, unitIndex, unitCount);
    end

    screenWidthPix = 960;
    screenHeightPix = 240;
    screenWidthDeg = 360;
    nativePixelWidthDeg = screenWidthDeg / screenWidthPix;
    pixelsPerBarBin = params.barBinWidthDeg / nativePixelWidthDeg;
    finalBinTrialCount = full(sum(trialSpatialMask, 1));
    nativePixelTrialCount = repelem(finalBinTrialCount, pixelsPerBarBin);
    nativePixelExposureSec = repelem(occupancyTimeSec, pixelsPerBarBin);
    countByBin = permute(reshape(nativePixelTrialCount, ...
        pixelsPerBarBin, []), [2 1]);
    exposureByBin = permute(reshape(nativePixelExposureSec, ...
        pixelsPerBarBin, []), [2 1]);

    includedWidthsDeg = double([trials(qa.analysisIncluded).Square_Size]);
    barWidthsDeg = unique(includedWidthsDeg);
    barWidthsPix = ceil(barWidthsDeg / nativePixelWidthDeg);
    barWidthTrialCount = arrayfun(@(widthDeg) ...
        sum(includedWidthsDeg == widthDeg), barWidthsDeg);

    payload = struct;
    payload.unitsSpikeCounts = unitsSpikeCounts;
    payload.unitsSpikeCountsSize = [unitCount, 1, xBinCount, timeBinCount];
    payload.unitPool = unitPool;
    payload.xPositions = xPositions;
    payload.yPositions = 0;
    payload.VSTimeWindow = params.VSTimeWindow;
    payload.timeWindowMs = params.VSTimeWindow * 1000;
    payload.timeBinWidthMs = params.timeBinSec * 1000;
    payload.timeBinEdges = timeEdgesSec;
    payload.isVerticalBar = true;
    payload.responseUnits = 'spike_count';
    payload.responseNormalization = 'none';
    payload.spikeCountDefinition = ...
        'each_qualifying_trial_contributes_once_per_final_spatial_bin';
    payload.occupancyTimeSec = occupancyTimeSec;
    payload.occupancyTimeSecSize = [1, xBinCount];
    payload.occupancyTimeDefinition = ...
        'sum_of_qualifying_trial_durations_per_final_spatial_bin';
    payload.stimulusGeometry = 'vertical_bar_full_height';
    payload.eventDefinition = 'trial_onset_for_each_covering_white_bar';
    payload.pixelTimingSource = ...
        'camera_frame_times_head_pose_and_on_list_times';
    payload.spatialAggregation = 'binary_final_bin_trial_coverage';
    payload.barWidthHandling = 'pooled';
    payload.mapInterpretation = 'coverage_conditioned_not_deconvolved';
    payload.barBinWidthDeg = params.barBinWidthDeg;
    payload.pixelsPerBarBin = pixelsPerBarBin;
    payload.nativePixelWidthDeg = nativePixelWidthDeg;
    payload.barWidthsDeg = barWidthsDeg;
    payload.barWidthsPix = barWidthsPix;
    payload.barWidthTrialCount = barWidthTrialCount;
    payload.barHeightPix = screenHeightPix;
    payload.screenSizePix = [screenWidthPix, screenHeightPix];
    payload.screenWidthDeg = screenWidthDeg;
    payload.nativePixelTrialCount = nativePixelTrialCount;
    payload.nativePixelExposureSec = nativePixelExposureSec;
    payload.nativePixelExposureDefinition = ...
        'final_bin_trial_duration_repeated_for_each_native_pixel';
    payload.meanNativePixelTrialCountByBin = ...
        reshape(mean(countByBin, 2), 1, []);
    payload.nativePixelTrialCountRangeByBin = ...
        [min(countByBin, [], 2), max(countByBin, [], 2)];
    payload.meanNativePixelExposureSecByBin = ...
        reshape(mean(exposureByBin, 2), 1, []);
    payload.nativePixelExposureSecRangeByBin = ...
        [min(exposureByBin, [], 2), max(exposureByBin, [], 2)];

    payload.freeMoving = struct;
    payload.freeMoving.coordinateDefinition = ...
        'wrap180(bar_bearing_deg - rotation_z_deg)';
    payload.freeMoving.motivePoseComponents = ...
        'Position X,Y and Rotation Z';
    payload.freeMoving.spatialAssignment = ...
        'bar_center_bin_visited_during_trial';
    payload.freeMoving.rigidBodyName = params.rigidBodyName;
    payload.freeMoving.calibration = calibration;
    payload.freeMoving.analysisIncluded = qa.analysisIncluded;
    payload.freeMoving.validTracking = qa.valid;
    payload.freeMoving.validTrackingDurationSec = qa.validTrackingDurationSec;
    payload.freeMoving.validTrackingExposureSec = reshape(exposure.sumSec, 1, []);
    payload.freeMoving.effectiveTrialCount = ...
        reshape(exposure.effectiveTrialCount, 1, []);
    payload.freeMoving.trialExposureSparse = struct( ...
        'trialIndex', exposure.trialIndex, ...
        'spatialBinIndex', exposure.pixelIndex, ...
        'valueSec', exposure.valueSec);

    jsonText = jsonencode(payload);
    fileId = fopen(params.rfmapOutputPath, 'w');
    assert(fileId >= 0, 'Could not open RF map output for writing.');
    cleanup = onCleanup(@() fclose(fileId));
    fprintf(fileId, '%s', jsonText);
end

function spikeCount = trialAlignedSpikeCounts(unitSpikeSec, trialOnsetSec, timeEdgesSec)
    trialCount = numel(trialOnsetSec);
    timeBinCount = numel(timeEdgesSec) - 1;
    spikeCount = zeros(trialCount, timeBinCount);
    for trialIndex = 1:trialCount
        windowStart = trialOnsetSec(trialIndex) + timeEdgesSec(1);
        windowEnd = trialOnsetSec(trialIndex) + timeEdgesSec(end);
        firstIndex = firstGreaterOrEqual(unitSpikeSec, windowStart);
        afterLastIndex = firstGreaterOrEqual(unitSpikeSec, windowEnd);
        if firstIndex < afterLastIndex
            relativeSpikeSec = unitSpikeSec(firstIndex:afterLastIndex - 1) - ...
                trialOnsetSec(trialIndex);
            spikeCount(trialIndex, :) = histcounts(relativeSpikeSec, timeEdgesSec);
        end
    end
end

function index = firstGreaterOrEqual(sortedValues, target)
    lower = 1;
    upper = numel(sortedValues) + 1;
    while lower < upper
        middle = floor((lower + upper) / 2);
        if middle <= numel(sortedValues) && sortedValues(middle) < target
            lower = middle + 1;
        else
            upper = middle;
        end
    end
    index = lower;
end
