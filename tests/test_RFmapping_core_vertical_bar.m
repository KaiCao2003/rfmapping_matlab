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
        trials, trialBoundaries, 960, 360, 3);

    testCase.verifyEqual(coverage.onBarWidthsDeg, [3 6 9 12]);
    testCase.verifyEqual(coverage.onBarWidthsPix, [8 16 24 32]);
    testCase.verifyEqual(coverage.onBarWidthTrialCount, [1 1 1 30]);
    testCase.verifyEmpty(coverage.offBarWidthsDeg);
    testCase.verifyEqual(coverage.pixelsPerBin, 8);
    testCase.verifyEqual(coverage.xPositionsDeg, -178.5:3:178.5);
    testCase.verifyTrue(issparse(coverage.onTrialPixelCoverage));

    % The first 12-degree bar covers pixels 1:32. The extra 3-degree bar
    % at the same center covers pixels 13:20 at its own trial onset.
    extraThreeDegreeTrial = 31;
    testCase.verifyEqual(find(coverage.onTrialPixelCoverage(1, :)), 1:32);
    testCase.verifyEqual(find(coverage.onTrialPixelCoverage( ...
        extraThreeDegreeTrial, :)), 13:20);
    testCase.verifyEqual(find(coverage.onTrialPixelCoverage(:, 13)).', ...
        [1 extraThreeDegreeTrial]);
    testCase.verifyEqual(coverage.trialStartTime(extraThreeDegreeTrial), 3.0, ...
        'AbsTol', 1e-12);
    testCase.verifyEqual(coverage.onNativePixelTrialCount(9:16), ...
        [1 1 1 1 2 2 2 2]);
    testCase.verifyEqual(coverage.onNativePixelExposureSec(9:16), ...
        [0.1 0.1 0.1 0.1 0.2 0.2 0.2 0.2], 'AbsTol', 1e-12);
end

function testTrialSpikeCountsKeepLegacyRightOpenWindow(testCase)
    spikeCount = RFmapping_trial_spike_counts([0; 0.01; 0.02], 0, [0 0.02], 2);
    testCase.verifyEqual(spikeCount, [1 1]);
end

function testVerticalBarOnNormalizesNativePixelsBeforeThreeDegreeMean(testCase)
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
    testCase.verifyEqual(payload.responseUnits, ...
        'mean_spikes_per_covering_trial_per_time_bin');
    testCase.verifyEqual(payload.responseNormalization, ...
        'per_native_pixel_trial_then_equal_pixel_mean');
    testCase.verifyEqual(payload.spatialAggregation, ...
        'equal_mean_of_normalized_native_pixels');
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

    responseSize = double(payload.unitsSpikeCountsSize(:).');
    response = reshape(double(payload.unitsSpikeCounts), responseSize);
    % Four pixels have 0 spikes / 1 trial; four have 1 spike / 2 trials.
    % Equal native-pixel averaging gives 0.25, while pool-then-divide gives 1/3.
    testCase.verifyEqual(response(1, 1, 2, 1), 0.25, 'AbsTol', 1e-12);
    testCase.verifyEqual(response(1, 1, 3, 1), 0.25, 'AbsTol', 1e-12);
    csvPath = fullfile(params.outputDirOn, ...
        'regular_synthetic_1_vertical_bar_pooled_bin3deg.csv');
    testCase.verifyEqual(exist(csvPath, 'file'), 2);
    csvTable = readtable(csvPath);
    testCase.verifyEqual(string(csvTable.pooled_bar_widths_deg(1)), ...
        "[3 6 9 12]");
    testCase.verifyEqual(string(csvTable.pooled_bar_width_trial_counts(1)), ...
        "[1 1 1 30]");
    testCase.verifyEqual(csvTable.bar_height_pix(1), 240);
    testCase.verifyEqual(numel(dir(fullfile(params.outputDirOn, ...
        'regular_vertical_bar_pooled_bin3deg', '*.pdf'))), 1);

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

    RFmapping_core_off(params);

    outputPath = fullfile(params.outputDirOff, ...
        ['regular_unitsSpikeCounts_synthetic_1_' ...
        'vertical_bar_pooled_bin3deg_off.rfmap']);
    payload = jsondecode(fileread(outputPath));
    testCase.verifyEqual(double(payload.unitsSpikeCountsSize(:).'), [1 1 120 2]);
    testCase.verifyEqual(payload.eventDefinition, ...
        'trial_onset_for_each_covering_black_bar');
    testCase.verifyEqual(payload.responseNormalization, ...
        'per_native_pixel_trial_then_equal_pixel_mean');
    responseSize = double(payload.unitsSpikeCountsSize(:).');
    response = reshape(double(payload.unitsSpikeCounts), responseSize);
    testCase.verifyEqual(response(1, 1, 2, 1), 0.25, 'AbsTol', 1e-12);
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
    try
        RFmapping_core_off(params);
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
    testCase.verifyFalse(isfield(payloadOn, 'responseNormalization'));

    fixtureRootOff = tempname;
    mkdir(fixtureRootOff);
    cleanupOff = onCleanup(@() cleanupFixture(fixtureRootOff));
    trialSpecsOff = squareTrialSpecs(0);
    paramsOff = writeSyntheticSession(fixtureRootOff, trialSpecsOff, ...
        trialBoundaries, spikeTimes, false);
    RFmapping_core_off(paramsOff);

    outputPathOff = fullfile(paramsOff.outputDirOff, ...
        'regular_unitsSpikeCounts_synthetic_1_off.rfmap');
    payloadOff = jsondecode(fileread(outputPathOff));
    testCase.verifyEqual(double(payloadOff.unitsSpikeCountsSize(:).'), [1 2 2 2]);
    testCase.verifyFalse(logical(payloadOff.isVerticalBar));
    testCase.verifyFalse(isfield(payloadOff, 'responseNormalization'));

    clear cleanupOff cleanupOn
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
