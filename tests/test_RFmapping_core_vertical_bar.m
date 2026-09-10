function tests = test_RFmapping_core_vertical_bar
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
    addpath(repositoryRoot);
    addpath(fullfile(repositoryRoot, 'Utils'));
    addpath(genpath(fullfile(repositoryRoot, 'buzcode-master', ...
        'externalPackages', 'FMAToolbox')));
    testCase.TestData.repositoryRoot = repositoryRoot;
end

function testVerticalBarCoverageUsesExactPixelsAndTrialTimes(testCase)
    trialSpecs = fullScreenBarTrialSpecs(1);
    trialCount = numel(trialSpecs);
    trialBoundaries = (0:0.1:trialCount * 0.1).';
    trials = trialSpecsToTrials(trialSpecs);

    coverage = RFmapping_vertical_bar_coverage( ...
        trials, trialBoundaries, 960, 360, 3, 1);

    testCase.verifyEqual(coverage.barWidthsDeg, [3 6 9 12]);
    testCase.verifyEqual(coverage.barWidthsPix, [8 16 24 32]);
    testCase.verifyEqual(coverage.barWidthTrialCount, [1 1 1 30]);
    offCoverage = RFmapping_vertical_bar_coverage( ...
        trials, trialBoundaries, 960, 360, 3, 0);
    testCase.verifyEmpty(offCoverage.barWidthsDeg);
    testCase.verifyEqual(coverage.pixelsPerBin, 8);
    testCase.verifyEqual(coverage.xPositionsDeg, -178.5:3:178.5);
    testCase.verifyTrue(issparse(coverage.trialPixelCoverage));

    % The first 12-degree bar covers pixels 1:32. The extra 3-degree bar
    % at the same center covers pixels 13:20 at its own trial onset.
    extraThreeDegreeTrial = 31;
    testCase.verifyEqual(find(coverage.trialPixelCoverage(1, :)), 1:32);
    testCase.verifyEqual(find(coverage.trialPixelCoverage( ...
        extraThreeDegreeTrial, :)), 13:20);
    testCase.verifyEqual(find(coverage.trialPixelCoverage(:, 13)).', ...
        [1 extraThreeDegreeTrial]);
    testCase.verifyEqual(coverage.trialStartTime(extraThreeDegreeTrial), 3.0, ...
        'AbsTol', 1e-12);
    testCase.verifyEqual(coverage.nativePixelTrialCount(9:16), ...
        [1 1 1 1 2 2 2 2]);
    testCase.verifyEqual(coverage.nativePixelExposureSec(9:16), ...
        [0.1 0.1 0.1 0.1 0.2 0.2 0.2 0.2], 'AbsTol', 1e-12);
end

function testTrialSpikeCountsKeepLegacyRightOpenWindow(testCase)
    spikeCount = RFmapping_trial_spike_counts([0; 0.01; 0.02], 0, [0 0.02], 2);
    testCase.verifyEqual(spikeCount, [1 1]);
end

function testSpatialOccupancyUsesEachModesTrialSelection(testCase)
    regularStim = struct;
    regularStim.PosX = [0; 0; 2; 0];
    regularStim.PosY = [0; 1; 0; 0];
    regularStim.Lum = [1; 1; 1; 0];
    regularStim.duration = [0.1; 0.2; 0.3; 0.4];
    regularOnMask = RFmapping_trial_spatial_mask(regularStim, [0 2], [0 1], ...
        false, false, [], [], 8, 1);
    regularOffMask = RFmapping_trial_spatial_mask(regularStim, [0 2], [0 1], ...
        false, false, [], [], 8, 0);
    regularOn = reshape(regularStim.duration.' * regularOnMask, 2, 2);
    regularOff = reshape(regularStim.duration.' * regularOffMask, 2, 2);
    testCase.verifyEqual(regularOn, [0.1 0.3; 0.2 0], 'AbsTol', 1e-12);
    testCase.verifyEqual(regularOff, [0.4 0; 0 0], 'AbsTol', 1e-12);

    movingStim = struct;
    movingStim.PosX = [1; 4; 7];
    movingStim.PosY = zeros(3, 1);
    movingStim.Lum = ones(3, 1);
    movingStim.duration = [0.1; 0.2; 0.3];
    movingMask = RFmapping_trial_spatial_mask(movingStim, 0:7, 0, ...
        true, false, 2, [], 8, 1);
    movingOccupancy = movingStim.duration.' * movingMask;
    testCase.verifyEqual(movingOccupancy, ...
        [0.1 0.1 0 0.2 0.2 0 0.3 0.3], 'AbsTol', 1e-12);

    allocentricStim = struct;
    allocentricStim.PosX = [0; 2];
    allocentricStim.PosY = zeros(2, 1);
    allocentricStim.Lum = ones(2, 1);
    allocentricStim.duration = [0.1; 0.2];
    allocentricMask = RFmapping_trial_spatial_mask( ...
        allocentricStim, -1:2, 0, false, true, [], 2, 8, 1);
    allocentricOccupancy = allocentricStim.duration.' * allocentricMask;
    testCase.verifyEqual(allocentricOccupancy, [0.1 0.1 0.2 0.2], ...
        'AbsTol', 1e-12);
end

function testVerticalBarOnStoresSpikeCountsAndOccupancy(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() cleanupFixture(fixtureRoot));

    trialSpecs = fullScreenBarTrialSpecs(1);
    trialCount = numel(trialSpecs);
    trialBoundaries = (0:0.1:trialCount * 0.1).';
    extraThreeDegreeTrial = 31;
    spikeTimes = trialBoundaries(extraThreeDegreeTrial) + 0.005;
    params = writeSyntheticSession(fixtureRoot, trialSpecs, ...
        trialBoundaries, spikeTimes, true);

    RFmapping_core(params);

    outputPath = fullfile(params.outputDirOn, ...
        ['regular_unitsSpikeCounts_synthetic_1_' ...
        'vertical_bar_pooled_bin3deg.rfmap']);
    payload = jsondecode(fileread(outputPath));
    testCase.verifyEqual(double(payload.unitsSpikeCountsSize(:).'), [1 1 120 2]);
    testCase.verifyEqual(double(payload.xPositions(:).'), -178.5:3:178.5);
    testCase.verifyEqual(double(payload.yPositions), 0);
    testCase.verifyTrue(logical(payload.isVerticalBar));
    testCase.verifyEqual(payload.eventDefinition, ...
        'trial_onset_for_each_covering_white_bar');
    testCase.verifyEqual(payload.responseUnits, 'spike_count');
    testCase.verifyEqual(payload.responseNormalization, 'none');
    testCase.verifyEqual(payload.spatialAggregation, ...
        'binary_final_bin_trial_coverage');
    testCase.verifyEqual(payload.barWidthHandling, 'pooled');
    testCase.verifyEqual(double(payload.barWidthsDeg(:).'), [3 6 9 12]);
    testCase.verifyEqual(double(payload.barWidthsPix(:).'), [8 16 24 32]);
    testCase.verifyEqual(double(payload.barWidthTrialCount(:).'), [1 1 1 30]);
    testCase.verifyEqual(double(payload.barHeightPix), 240);
    testCase.verifyEqual(double(payload.nativePixelTrialCount(9:16)).', ...
        [1 1 1 1 2 2 2 2]);
    testCase.verifyEqual(double(payload.meanNativePixelTrialCountByBin(2)), 1.5);
    testCase.verifyEqual(double(payload.nativePixelTrialCountRangeByBin(2, :)), ...
        [1 2]);
    testCase.verifyEqual(double(payload.occupancyTimeSecSize(:).'), [1 120]);
    occupancyTimeSec = double(payload.occupancyTimeSec(:).');
    testCase.verifyEqual(occupancyTimeSec(1:4), [0.1 0.2 0.2 0.1], ...
        'AbsTol', 1e-12);

    responseSize = double(payload.unitsSpikeCountsSize(:).');
    response = reshape(double(payload.unitsSpikeCounts), responseSize);
    % The extra 3-degree trial contributes once to each bin it overlaps.
    testCase.verifyEqual(response(1, 1, 2, 1), 1);
    testCase.verifyEqual(response(1, 1, 3, 1), 1);
    csvPath = fullfile(params.outputDirOn, ...
        'regular_synthetic_1_vertical_bar_pooled_bin3deg.csv');
    testCase.verifyEqual(exist(csvPath, 'file'), 2);
    csvTable = readtable(csvPath);
    testCase.verifyEqual(string(csvTable.pooled_bar_widths_deg(1)), ...
        "[3 6 9 12]");
    testCase.verifyEqual(string(csvTable.pooled_bar_width_trial_counts(1)), ...
        "[1 1 1 30]");
    testCase.verifyEqual(csvTable.bar_height_pix(1), 240);
    testCase.verifyEqual(csvTable.occupancy_time_sec(2), 0.2, ...
        'AbsTol', 1e-12);
    testCase.verifyEqual(string(csvTable.response_units(1)), ...
        "spike_count_in_analysis_window");
    testCase.verifyEqual(numel(dir(fullfile(params.outputDirOn, ...
        'regular_vertical_bar_pooled_bin3deg', '*.pdf'))), 1);

    params = rmfield(params, ...
        {'isBackgroundMoving', 'isAllocentricPixelBins', 'rotationOffsetSign'});
    RFmapping_core_fm(params);
    testCase.verifyEqual(jsondecode(fileread(outputPath)), payload);
    testCase.verifyEqual(readtable(csvPath), csvTable);

    clear cleanup
end

function testVerticalBarOffUsesBlackBarTrialOnsets(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() cleanupFixture(fixtureRoot));

    trialSpecs = fullScreenBarTrialSpecs(0);
    trialCount = numel(trialSpecs);
    trialBoundaries = (0:0.1:trialCount * 0.1).';
    extraThreeDegreeTrial = 31;
    spikeTimes = trialBoundaries(extraThreeDegreeTrial) + 0.005;
    params = writeSyntheticSession(fixtureRoot, trialSpecs, ...
        trialBoundaries, spikeTimes, true);

    params.lum = 0;
    RFmapping_core(params);

    outputPath = fullfile(params.outputDirOff, ...
        ['regular_unitsSpikeCounts_synthetic_1_' ...
        'vertical_bar_pooled_bin3deg_off.rfmap']);
    payload = jsondecode(fileread(outputPath));
    testCase.verifyEqual(double(payload.unitsSpikeCountsSize(:).'), [1 1 120 2]);
    testCase.verifyEqual(payload.eventDefinition, ...
        'trial_onset_for_each_covering_black_bar');
    testCase.verifyEqual(payload.responseUnits, 'spike_count');
    testCase.verifyEqual(payload.responseNormalization, 'none');
    occupancyTimeSec = double(payload.occupancyTimeSec(:).');
    testCase.verifyEqual(occupancyTimeSec(1:4), [0.1 0.2 0.2 0.1], ...
        'AbsTol', 1e-12);
    responseSize = double(payload.unitsSpikeCountsSize(:).');
    response = reshape(double(payload.unitsSpikeCounts), responseSize);
    testCase.verifyEqual(response(1, 1, 2, 1), 1);
    testCase.verifyEqual(exist(fullfile(params.outputDirOff, ...
        'regular_synthetic_1_vertical_bar_pooled_bin3deg_off.csv'), 'file'), 2);
    testCase.verifyEqual(numel(dir(fullfile(params.outputDirOff, ...
        'regular_vertical_bar_pooled_bin3deg', '*.pdf'))), 1);

    clear cleanup
end

function testVerticalBarOffRejectsWhiteOnlySession(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() cleanupFixture(fixtureRoot));

    trialSpecs = fullScreenBarTrialSpecs(1);
    trialCount = numel(trialSpecs);
    trialBoundaries = (0:0.1:trialCount * 0.1).';
    params = writeSyntheticSession(fixtureRoot, trialSpecs, ...
        trialBoundaries, 0.005, true);

    didReject = false;
    params.lum = 0;
    try
        RFmapping_core(params);
    catch exception
        didReject = true;
        testCase.verifySubstring(exception.message, ...
            'requires black-bar trials');
    end
    testCase.verifyTrue(didReject);

    clear cleanup
end

function testSquareModesKeepLegacyShapeAndFileNames(testCase)
    fixtureRootOn = tempname;
    mkdir(fixtureRootOn);
    cleanupOn = onCleanup(@() cleanupFixture(fixtureRootOn));

    trialSpecsOn = squareTrialSpecs(1);
    trialBoundaries = (0:0.1:0.4).';
    spikeTimes = trialBoundaries(1:end - 1) + 0.005;
    paramsOn = writeSyntheticSession(fixtureRootOn, trialSpecsOn, ...
        trialBoundaries, spikeTimes, false);
    RFmapping_core(paramsOn);

    outputPathOn = fullfile(paramsOn.outputDirOn, ...
        'regular_unitsSpikeCounts_synthetic_1.rfmap');
    payloadOn = jsondecode(fileread(outputPathOn));
    testCase.verifyEqual(double(payloadOn.unitsSpikeCountsSize(:).'), [1 2 2 2]);
    testCase.verifyFalse(logical(payloadOn.isVerticalBar));
    testCase.verifyEqual(payloadOn.responseUnits, 'spike_count');
    testCase.verifyEqual(payloadOn.responseNormalization, 'none');
    testCase.verifyEqual(double(payloadOn.occupancyTimeSecSize(:).'), [2 2]);
    testCase.verifyEqual(double(payloadOn.occupancyTimeSec), 0.1 * ones(2), ...
        'AbsTol', 1e-12);

    paramsFm = rmfield(paramsOn, ...
        {'isBackgroundMoving', 'isAllocentricPixelBins', 'rotationOffsetSign'});
    RFmapping_core_fm(paramsFm);
    testCase.verifyEqual(jsondecode(fileread(outputPathOn)), payloadOn);

    fixtureRootOff = tempname;
    mkdir(fixtureRootOff);
    cleanupOff = onCleanup(@() cleanupFixture(fixtureRootOff));
    trialSpecsOff = squareTrialSpecs(0);
    paramsOff = writeSyntheticSession(fixtureRootOff, trialSpecsOff, ...
        trialBoundaries, spikeTimes, false);
    paramsOff.lum = 0;
    RFmapping_core(paramsOff);

    outputPathOff = fullfile(paramsOff.outputDirOff, ...
        'regular_unitsSpikeCounts_synthetic_1_off.rfmap');
    payloadOff = jsondecode(fileread(outputPathOff));
    testCase.verifyEqual(double(payloadOff.unitsSpikeCountsSize(:).'), [1 2 2 2]);
    testCase.verifyFalse(logical(payloadOff.isVerticalBar));
    testCase.verifyEqual(payloadOff.responseUnits, 'spike_count');
    testCase.verifyEqual(payloadOff.responseNormalization, 'none');
    testCase.verifyEqual(double(payloadOff.occupancyTimeSecSize(:).'), [2 2]);
    testCase.verifyEqual(double(payloadOff.occupancyTimeSec), 0.1 * ones(2), ...
        'AbsTol', 1e-12);

    clear cleanupOff cleanupOn
end

function testLumSelectsTrialsAndNamesOutputs(testCase)
    lumValues = [1 0 0.5];
    suffixes = {'', '_off', '_gray'};
    colors = {'white', 'black', 'gray'};
    for isVerticalBar = [false true]
        fixtureRoot = tempname;
        mkdir(fixtureRoot);
        cleanup = onCleanup(@() cleanupFixture(fixtureRoot));

        if isVerticalBar
            trialSpecs = [fullScreenBarTrialSpecs(1), ...
                fullScreenBarTrialSpecs(0), fullScreenBarTrialSpecs(0.5)];
            geometrySuffix = '_vertical_bar_pooled_bin3deg';
            coveredBinCount = 4;
        else
            trialSpecs = [squareTrialSpecs(1), squareTrialSpecs(0), ...
                squareTrialSpecs(0.5)];
            geometrySuffix = '';
            coveredBinCount = 1;
        end
        trialsPerLum = numel(trialSpecs) / 3;
        durations = repelem([0.1; 0.2; 0.3], trialsPerLum);
        trialBoundaries = [0; cumsum(durations)];
        spikeTimes = [0.005; ...
            trialBoundaries(trialsPerLum + 1) + [0.004; 0.006]; ...
            trialBoundaries(2 * trialsPerLum + 1) + [0.003; 0.005; 0.007]];
        params = writeSyntheticSession(fixtureRoot, trialSpecs, ...
            trialBoundaries, spikeTimes, isVerticalBar);

        for lumIndex = 1:3
            params.lum = lumValues(lumIndex);
            RFmapping_core(params);
            suffix = suffixes{lumIndex};
            outputDir = fullfile(fixtureRoot, 'synthetic', 'synthetic_1', ...
                'data', ['rfmapping', suffix], 'good', '0_20_10ms', 'ProbeA');
            payload = jsondecode(fileread(fullfile(outputDir, ...
                ['regular_unitsSpikeCounts_synthetic_1', geometrySuffix, suffix, '.rfmap'])));
            response = double(payload.unitsSpikeCounts);
            testCase.verifyEqual(response(1), lumIndex);
            testCase.verifyEqual(sum(response(:)), lumIndex * coveredBinCount);
            testCase.verifyEqual(double(payload.occupancyTimeSec(1)), ...
                lumIndex * 0.1, 'AbsTol', 1e-12);
            csvTable = readtable(fullfile(outputDir, ...
                ['regular_synthetic_1', geometrySuffix, suffix, '.csv']));
            testCase.verifyEqual(sum(csvTable.rf_value), lumIndex * coveredBinCount);
            testCase.verifyEqual(exist(fullfile(outputDir, ...
                ['regular', geometrySuffix], ['001_unit_1', suffix, '.pdf']), 'file'), 2);
            if isVerticalBar
                eventDefinition = ['trial_onset_for_each_covering_', colors{lumIndex}, '_bar'];
                testCase.verifyEqual(payload.eventDefinition, eventDefinition);
                testCase.verifyEqual(string(csvTable.event_definition(1)), string(eventDefinition));
                testCase.verifyEqual(double(payload.barWidthTrialCount(:).'), [1 1 1 30]);
            end
        end
        clear cleanup
    end
end

function testRotationStoresMatchingCoarseBinOccupancy(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() cleanupFixture(fixtureRoot));

    trialSpecs = [ ...
        struct('x', -9, 'y', 0, 'size', 6, 'luminance', 1), ...
        struct('x', -3, 'y', 0, 'size', 6, 'luminance', 1), ...
        struct('x',  3, 'y', 0, 'size', 6, 'luminance', 1), ...
        struct('x',  9, 'y', 0, 'size', 6, 'luminance', 1)];
    trialBoundaries = [0; 0.1; 0.3; 0.6; 1.0];
    spikeTimes = trialBoundaries(1:end - 1) + 0.005;
    params = writeSyntheticSession(fixtureRoot, trialSpecs, ...
        trialBoundaries, spikeTimes, false);
    params.isRotation = true;
    params.total_deg = 24;
    params.screenWidthPix = 24;
    params.screenDeg = 24;
    writeNpy(fullfile(fixtureRoot, 'synthetic', 'synthetic_1', ...
        'data', 'hd_trials_times.npy'), zeros(4, 1), '<f8');

    RFmapping_core(params);

    outputPath = fullfile(params.outputDirOn, ...
        'rotation_30_unitsSpikeCounts_synthetic_1.rfmap');
    payload = jsondecode(fileread(outputPath));
    testCase.verifyEqual(double(payload.unitsSpikeCountsSize(:).'), [1 1 4 2]);
    testCase.verifyEqual(double(payload.xPositions(:).'), [-9 -3 3 9]);
    testCase.verifyEqual(double(payload.occupancyTimeSec(:).'), ...
        [0.1 0.2 0.3 0.4], 'AbsTol', 1e-12);
    response = reshape(double(payload.unitsSpikeCounts), ...
        double(payload.unitsSpikeCountsSize(:).'));
    testCase.verifyEqual(reshape(response(1, 1, :, 1), 1, []), ones(1, 4));

    csvTable = readtable(fullfile(params.outputDirOn, ...
        'rotation_30_synthetic_1.csv'));
    testCase.verifyEqual(csvTable.occupancy_time_sec(:).', ...
        [0.1 0.2 0.3 0.4], 'AbsTol', 1e-12);

    clear cleanup
end

function testFmRotationPreservesFineAndCoarseCountsAcrossWrap(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() cleanupFixture(fixtureRoot));

    % The white trial is shifted from pixel 1 to pixel 23. Its four-pixel
    % footprint wraps across zero; the black trial contributes nothing.
    trialSpecs = [ ...
        struct('x', -11, 'y', 0, 'size', 4, 'luminance', 1), ...
        struct('x', -11, 'y', 0, 'size', 4, 'luminance', 0)];
    params = writeSyntheticSession(fixtureRoot, trialSpecs, ...
        [0; 0.1; 0.3], [0.005; 0.105], false);
    params = rmfield(params, ...
        {'isBackgroundMoving', 'isAllocentricPixelBins', 'rotationOffsetSign'});
    params.isRotation = true;
    params.total_deg = 24;
    params.screenWidthPix = 24;
    params.screenDeg = 24;
    params.sessionList = "1";
    writeNpy(fullfile(fixtureRoot, 'synthetic', 'synthetic_1', ...
        'data', 'hd_trials_times.npy'), [2; 2], '<f8');

    params.isFineResolution = true;
    RFmapping_core_fm(params);
    finePath = fullfile(params.outputDirOn, ...
        'rotation_unitsSpikeCounts_synthetic_1.rfmap');
    fine = jsondecode(fileread(finePath));
    testCase.verifyEqual(double(fine.unitsSpikeCountsSize(:).'), [1 1 24 2]);
    testCase.verifyEqual(double(fine.xPositions(:).'), 0:23);
    fineResponse = reshape(double(fine.unitsSpikeCounts), [24 2]);
    expectedFine = zeros(24, 2);
    expectedFine([1 22 23 24], 1) = 1;
    testCase.verifyEqual(fineResponse, expectedFine);
    testCase.verifyEqual(double(fine.occupancyTimeSec(:)), ...
        expectedFine(:, 1) * 0.1, 'AbsTol', 1e-12);
    fineCsv = readtable(fullfile(params.outputDirOn, ...
        'rotation_synthetic_1.csv'));
    testCase.verifyEqual(fineCsv.rf_value, expectedFine(:, 1));

    params.isFineResolution = false;
    RFmapping_core_fm(params);
    coarsePath = fullfile(params.outputDirOn, ...
        'rotation_30_unitsSpikeCounts_synthetic_1.rfmap');
    coarse = jsondecode(fileread(coarsePath));
    testCase.verifyEqual(double(coarse.unitsSpikeCountsSize(:).'), [1 1 6 2]);
    testCase.verifyEqual(double(coarse.xPositions(:).'), -10:4:10);
    expectedCoarse = [1; 0; 0; 0; 0; 1];
    testCase.verifyEqual(reshape(double(coarse.unitsSpikeCounts), [6 2]), ...
        [expectedCoarse zeros(6, 1)]);
    testCase.verifyEqual(double(coarse.occupancyTimeSec(:)), ...
        expectedCoarse * 0.1, 'AbsTol', 1e-12);
    coarseCsv = readtable(fullfile(params.outputDirOn, ...
        'rotation_30_synthetic_1.csv'));
    testCase.verifyEqual(coarseCsv.rf_value, expectedCoarse);
    testCase.verifyEqual(coarseCsv.occupancy_time_sec, ...
        expectedCoarse * 0.1, 'AbsTol', 1e-12);

    clear cleanup
end

function specs = fullScreenBarTrialSpecs(luminance)
    xPositions = -174:12:174;
    specs = repmat(struct('x', 0, 'y', 0, 'size', 12, ...
        'luminance', luminance), 1, numel(xPositions) + 3);
    for trialIndex = 1:numel(xPositions)
        specs(trialIndex).x = xPositions(trialIndex);
    end
    specs(31) = struct('x', -174, 'y', 0, 'size', 3, ...
        'luminance', luminance);
    specs(32) = struct('x', -162, 'y', 0, 'size', 6, ...
        'luminance', luminance);
    specs(33) = struct('x', -150, 'y', 0, 'size', 9, ...
        'luminance', luminance);
end

function specs = squareTrialSpecs(luminance)
    specs = [ ...
        struct('x', -6, 'y', -6, 'size', 12, 'luminance', luminance), ...
        struct('x',  6, 'y', -6, 'size', 12, 'luminance', luminance), ...
        struct('x', -6, 'y',  6, 'size', 12, 'luminance', luminance), ...
        struct('x',  6, 'y',  6, 'size', 12, 'luminance', luminance)];
end

function trials = trialSpecsToTrials(trialSpecs)
    trials = repmat(struct('Square_PositionX', 0, 'Square_PositionY', 0, ...
        'Square_Size', 0, 'Square_Luminance', 1), numel(trialSpecs), 1);
    for trialIndex = 1:numel(trialSpecs)
        trials(trialIndex).Square_PositionX = trialSpecs(trialIndex).x;
        trials(trialIndex).Square_PositionY = trialSpecs(trialIndex).y;
        trials(trialIndex).Square_Size = trialSpecs(trialIndex).size;
        trials(trialIndex).Square_Luminance = trialSpecs(trialIndex).luminance;
    end
end

function params = writeSyntheticSession(fixtureRoot, trialSpecs, ...
        trialBoundaries, spikeTimes, isVerticalBar)

    date = 'synthetic';
    session = '_1';
    sessionRoot = fullfile(fixtureRoot, date, [date, session]);
    dataRoot = fullfile(sessionRoot, 'data');
    probeDataRoot = fullfile(dataRoot, 'probeA');
    kilosortRoot = fullfile(sessionRoot, 'kilosort', 'ProbeA', 'kilosort_1');
    mkdir(probeDataRoot);
    mkdir(kilosortRoot);

    trials = trialSpecsToTrials(trialSpecs);
    trialsPath = fullfile(sessionRoot, [date, '.mat']);
    save(trialsPath, 'trials');

    writeNpy(fullfile(dataRoot, 'on_list_times.npy'), ...
        double(trialBoundaries), '<f8');
    writeNpy(fullfile(probeDataRoot, 'adc_spike_time.npy'), ...
        double(spikeTimes), '<f8');
    writeNpy(fullfile(kilosortRoot, 'spike_clusters.npy'), ...
        ones(numel(spikeTimes), 1, 'int32'), '<i4');
    labelFile = fopen(fullfile(kilosortRoot, 'cluster_KSLabel.tsv'), 'w');
    fprintf(labelFile, 'cluster_id\tKSLabel\n1\tgood\n');
    fclose(labelFile);

    params.lum = 1;
    params.onlyReadGoodUnits = true;
    params.isBackgroundMoving = false;
    params.isAllocentricPixelBins = false;
    params.isRotation = false;
    params.rotationOffsetSign = 1;
    params.isFineResolution = false;
    params.isUseRealCoordinate = true;
    params.isVerticalBar = isVerticalBar;
    params.barBinWidthDeg = 3;
    params.date = date;
    params.probelist = 'A';
    params.sessionList = '1';
    params.total_deg = 360;
    params.screenWidthPix = 960;
    params.screenHeightPix = 240;
    params.screenDeg = 360;
    params.VSTimeWindow = [0 0.02];
    params.nbins = 2;
    params.saveinjson = false;
    params.base_dir = [fixtureRoot, filesep];
    params.trialsPath = trialsPath;

    timeFolder = '0_20_10ms';
    params.outputDirOn = fullfile(sessionRoot, 'data', 'rfmapping', ...
        'good', timeFolder, 'ProbeA');
    params.outputDirOff = fullfile(sessionRoot, 'data', 'rfmapping_off', ...
        'good', timeFolder, 'ProbeA');
end

function writeNpy(filePath, values, dtypeDescription)
    shapeText = sprintf('%d,', numel(values));
    header = sprintf(['{''descr'': ''%s'', ''fortran_order'': False, ' ...
        '''shape'': (%s), }'], dtypeDescription, shapeText);
    preambleLength = 10;
    paddingLength = mod(16 - mod(preambleLength + numel(header) + 1, 16), 16);
    header = [header, repmat(' ', 1, paddingLength), newline];

    fileId = fopen(filePath, 'w', 'ieee-le');
    fwrite(fileId, [147 double('NUMPY')], 'uint8');
    fwrite(fileId, [1 0], 'uint8');
    fwrite(fileId, numel(header), 'uint16');
    fwrite(fileId, header, 'char');
    if strcmp(dtypeDescription, '<f8')
        fwrite(fileId, values, 'double');
    else
        fwrite(fileId, values, 'int32');
    end
    fclose(fileId);
end

function cleanupFixture(fixtureRoot)
    close all force;
    if exist(fixtureRoot, 'dir') == 7
        rmdir(fixtureRoot, 's');
    end
end
