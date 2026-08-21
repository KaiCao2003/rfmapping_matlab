function tests = test_rfmapping_core_fm_bar
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
    addpath(repositoryRoot);
    addpath(fullfile(repositoryRoot, 'Utils'));
    testCase.TestData.repositoryRoot = repositoryRoot;
end

function testSourceBoundsPureYawAndAzimuthSeam(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() rmdir(fixtureRoot, 's'));

    trialSpecs = [ ...
        struct('x', 6,    'y', 0,   'size', 12, 'yaw', 0,   'luminance', 1), ...
        struct('x', -174, 'y', 0,   'size', 12, 'yaw', 0,   'luminance', 1), ...
        struct('x', 6,    'y', 0,   'size', 9,  'yaw', 0,   'luminance', 1), ...
        struct('x', 6,    'y', 0,   'size', 6,  'yaw', 0,   'luminance', 1), ...
        struct('x', 6,    'y', 0,   'size', 3,  'yaw', 0,   'luminance', 1), ...
        struct('x', 6,    'y', 0,   'size', 12, 'yaw', 10,  'luminance', 1), ...
        struct('x', 6,    'y', 0,   'size', 12, 'yaw', 186, 'luminance', 1)];
    trialOnsets = (0:0.1:0.6).';
    trialBoundaries = (0:0.1:0.7).';
    cameraTimes = reshape(trialOnsets.' + [0; 0.05], [], 1);
    rotationsDeg = zeros(numel(cameraTimes), 3);
    for trialIndex = 1:numel(trialSpecs)
        rowIndices = (2 * trialIndex - 1):(2 * trialIndex);
        rotationsDeg(rowIndices, 3) = trialSpecs(trialIndex).yaw;
    end
    positionsMm = repmat([0 0 1000], numel(cameraTimes), 1);
    spikeTimes = trialOnsets + 0.005;

    params = writeSyntheticSession(fixtureRoot, trialSpecs, trialBoundaries, ...
        cameraTimes, rotationsDeg, positionsMm, spikeTimes, ones(size(spikeTimes), 'int32'));
    params.VSTimeWindow = [0 0.01];
    params.timeBinSec = 0.01;
    rfmapping_core_fm_bar(params);

    sourcePixelCount = double(h5read(params.rfmapOutputPath, ...
        '/trials/source_pixel_count'));
    testCase.verifyEqual(sourcePixelCount, ...
        [7920; 7680; 6000; 4080; 2160; 7920; 7920]);
    testCase.verifyEqual(double(h5read(params.rfmapOutputPath, ...
        '/trials/stimulus_x_deg')), [trialSpecs.x].');
    testCase.verifyEqual(double(h5read(params.rfmapOutputPath, ...
        '/tracking/camera_frame_time_sec')), cameraTimes, 'AbsTol', 1e-12);

    trialIndex = double(h5read(params.rfmapOutputPath, ...
        '/trials/exposure_sparse/trial_index'));
    pixelIndex = double(h5read(params.rfmapOutputPath, ...
        '/trials/exposure_sparse/pixel_index'));
    exposureSec = double(h5read(params.rfmapOutputPath, ...
        '/trials/exposure_sparse/value_sec'));
    azimuthCentersDeg = double(h5read(params.rfmapOutputPath, ...
        '/axes/azimuth_centers_deg'));
    elevationCentersDeg = double(h5read(params.rfmapOutputPath, ...
        '/axes/elevation_centers_deg'));

    yawZeroCenter = trialAzimuthCenter(1, trialIndex, pixelIndex, ...
        exposureSec, elevationCentersDeg, azimuthCentersDeg);
    yawTenCenter = trialAzimuthCenter(6, trialIndex, pixelIndex, ...
        exposureSec, elevationCentersDeg, azimuthCentersDeg);
    yawShiftDeg = mod(yawTenCenter - yawZeroCenter + 180, 360) - 180;
    testCase.verifyEqual(yawShiftDeg, -10, 'AbsTol', 0.75);

    seamPixels = pixelIndex(trialIndex == 7);
    [~, seamAzimuthIndices] = ind2sub( ...
        [numel(elevationCentersDeg), numel(azimuthCentersDeg)], seamPixels);
    testCase.verifyTrue(any(seamAzimuthIndices == 1));
    testCase.verifyTrue(any(seamAzimuthIndices == numel(azimuthCentersDeg)));

    clear cleanup
end

function testExposureNormalizationMissingTrackingAndHalfOpenBins(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() rmdir(fixtureRoot, 's'));

    trialSpecs = [ ...
        struct('x', 6, 'y', 0, 'size', 12, 'yaw', 0, 'luminance', 1), ...
        struct('x', 6, 'y', 0, 'size', 12, 'yaw', 0, 'luminance', 1)];
    trialBoundaries = [0; 0.1; 0.2];
    cameraTimes = [0; 0.05; 0.1; 0.15];
    rotationsDeg = zeros(4, 3);
    rotationsDeg(2, :) = NaN;
    positionsMm = repmat([0 0 1000], 4, 1);
    positionsMm(4, :) = NaN;

    % Spikes exactly at +10 ms test the half-open [0, 10 ms) bin.
    spikeTimes = [0.005; 0.010; 0.105; 0.110];
    params = writeSyntheticSession(fixtureRoot, trialSpecs, trialBoundaries, ...
        cameraTimes, rotationsDeg, positionsMm, spikeTimes, ones(4, 1, 'int32'));
    params.VSTimeWindow = [0 0.01];
    params.timeBinSec = 0.01;
    rfmapping_core_fm_bar(params);

    validTrackingDurationSec = double(h5read(params.rfmapOutputPath, ...
        '/trials/valid_tracking_duration_sec'));
    testCase.verifyEqual(validTrackingDurationSec, [0.1; 0.05], 'AbsTol', 1e-12);
    testCase.verifyEqual(logical(h5read(params.rfmapOutputPath, ...
        '/trials/valid')), [true; true]);

    exposureSec = double(h5read(params.rfmapOutputPath, '/rf/exposure_sec'));
    rateHz = double(h5read(params.rfmapOutputPath, '/rf/rate_hz'));
    positiveRate = rateHz(rateHz > 0);
    testCase.verifyNotEmpty(positiveRate);
    testCase.verifyEqual(positiveRate, 100 * ones(size(positiveRate)), 'AbsTol', 1e-10);
    testCase.verifyEqual(max(exposureSec(:)), 0.15, 'AbsTol', 1e-12);
    testCase.verifyTrue(all(isfinite(rateHz(:))));
    zeroExposureMask = exposureSec == 0;
    testCase.verifyTrue(any(zeroExposureMask(:)));
    [zeroElevationIndex, zeroAzimuthIndex] = find(zeroExposureMask, 1);
    testCase.verifyEqual(rateHz(:, zeroElevationIndex, zeroAzimuthIndex, :), ...
        zeros(size(rateHz(:, zeroElevationIndex, zeroAzimuthIndex, :))));

    clear cleanup
end

function testPitchAndRollUseFullMotiveXyzRotation(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() rmdir(fixtureRoot, 's'));

    trialSpecs = [ ...
        struct('x', 6, 'y', 0, 'size', 12, 'yaw', 0, 'luminance', 1), ...
        struct('x', 6, 'y', 0, 'size', 12, 'yaw', 0, 'luminance', 1), ...
        struct('x', 6, 'y', 0, 'size', 12, 'yaw', 0, 'luminance', 1)];
    trialBoundaries = (0:0.1:0.3).';
    cameraTimes = [0; 0.05; 0.1; 0.15; 0.2; 0.25];
    rotationsDeg = [ ...
        0 0 0; 0 0 0; ...
        20 0 0; 20 0 0; ...
        0 20 0; 0 20 0];
    positionsMm = repmat([0 0 1000], 6, 1);
    spikeTimes = [0.005; 0.105; 0.205];
    params = writeSyntheticSession(fixtureRoot, trialSpecs, trialBoundaries, ...
        cameraTimes, rotationsDeg, positionsMm, spikeTimes, ones(3, 1, 'int32'));
    rfmapping_core_fm_bar(params);

    trialIndex = double(h5read(params.rfmapOutputPath, ...
        '/trials/exposure_sparse/trial_index'));
    pixelIndex = double(h5read(params.rfmapOutputPath, ...
        '/trials/exposure_sparse/pixel_index'));
    zeroPosePixels = pixelIndex(trialIndex == 1);
    xRotationPixels = pixelIndex(trialIndex == 2);
    yRotationPixels = pixelIndex(trialIndex == 3);
    testCase.verifyFalse(isequal(zeroPosePixels, xRotationPixels));
    testCase.verifyFalse(isequal(zeroPosePixels, yRotationPixels));

    clear cleanup
end

function testOffTrialsAreExcluded(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() rmdir(fixtureRoot, 's'));

    trialSpecs = [ ...
        struct('x', 6, 'y', 0, 'size', 12, 'yaw', 0, 'luminance', 1), ...
        struct('x', 6, 'y', 0, 'size', 12, 'yaw', 0, 'luminance', 0)];
    trialBoundaries = [0; 0.1; 0.2];
    cameraTimes = [0; 0.05; 0.1; 0.15];
    rotationsDeg = zeros(4, 3);
    positionsMm = repmat([0 0 1000], 4, 1);
    spikeTimes = [0.005; 0.105; 0.106; 0.107];
    params = writeSyntheticSession(fixtureRoot, trialSpecs, trialBoundaries, ...
        cameraTimes, rotationsDeg, positionsMm, spikeTimes, ones(4, 1, 'int32'));
    rfmapping_core_fm_bar(params);

    analysisIncluded = logical(h5read(params.rfmapOutputPath, ...
        '/trials/analysis_included'));
    testCase.verifyEqual(analysisIncluded, [true; false]);
    testCase.verifyEqual(h5readatt(params.rfmapOutputPath, '/', ...
        'spatial_grid'), 'full_sphere_1deg');
    testCase.verifyEqual(h5readatt(params.rfmapOutputPath, '/', ...
        'stimulus_geometry'), 'vertical_bar_full_source_height');
    testCase.verifyEqual(numel(h5read(params.rfmapOutputPath, ...
        '/axes/azimuth_centers_deg')), 360);
    testCase.verifyEqual(numel(h5read(params.rfmapOutputPath, ...
        '/axes/elevation_centers_deg')), 180);
    testCase.verifyEqual(h5readatt(params.rfmapOutputPath, '/', ...
        'trial_selection'), 'ON: Square_Luminance == 1');
    testCase.verifyEqual(double(h5readatt(params.rfmapOutputPath, '/', ...
        'zero_exposure_rate_hz')), 0);
    exposureSec = double(h5read(params.rfmapOutputPath, '/rf/exposure_sec'));
    testCase.verifyEqual(max(exposureSec(:)), 0.1, 'AbsTol', 1e-12);
    positiveRate = double(h5read(params.rfmapOutputPath, '/rf/rate_hz'));
    positiveRate = positiveRate(positiveRate > 0);
    testCase.verifyNotEmpty(positiveRate);
    testCase.verifyEqual(positiveRate, 100 * ones(size(positiveRate)), 'AbsTol', 1e-10);

    clear cleanup
end

function testCurrentGuiCalibrationSchemaIsAccepted(testCase)
    fixtureRoot = tempname;
    mkdir(fixtureRoot);
    cleanup = onCleanup(@() rmdir(fixtureRoot, 's'));

    trialSpecs = struct( ...
        'x', 6, 'y', 0, 'size', 12, 'yaw', 0, 'luminance', 1);
    trialBoundaries = [0; 0.1];
    cameraTimes = [0; 0.05];
    rotationsDeg = [15 -10 25; 15 -10 25];
    positionsMm = [0 0 240; 0 0 240];
    spikeTimes = 0.005;
    params = writeSyntheticSession(fixtureRoot, trialSpecs, trialBoundaries, ...
        cameraTimes, rotationsDeg, positionsMm, spikeTimes, int32(1));
    params.calibPath = fullfile(testCase.TestData.repositoryRoot, ...
        'tests', 'fixtures', 'current_gui_schema.calib');
    params.VSTimeWindow = [0 0.01];
    params.timeBinSec = 0.01;
    rfmapping_core_fm_bar(params);

    testCase.verifyEqual(exist(params.rfmapOutputPath, 'file'), 2);
    calibrationBytes = uint8(h5read(params.rfmapOutputPath, ...
        '/calibration/json_utf8'));
    storedCalibration = jsondecode(native2unicode( ...
        calibrationBytes(:).', 'UTF-8'));
    testCase.verifyEqual(storedCalibration.schema_version, 'rf-calib-1.0');
    testCase.verifyEqual(storedCalibration.head.forward_local_unit, [1; 0; 0]);
    testCase.verifyEqual(storedCalibration.head.up_local_unit, [0; 0; 1]);
    testCase.verifyTrue(isfield(storedCalibration.qa, 'screen_head_relation'));
    testCase.verifyTrue(isfield(storedCalibration.qa, ...
        'head_direction_calibration'));

    clear cleanup
end

function centerDeg = trialAzimuthCenter(selectedTrial, trialIndex, pixelIndex, ...
        exposureSec, elevationCentersDeg, azimuthCentersDeg)
    selected = trialIndex == selectedTrial;
    [~, azimuthIndices] = ind2sub( ...
        [numel(elevationCentersDeg), numel(azimuthCentersDeg)], pixelIndex(selected));
    anglesRad = deg2rad(azimuthCentersDeg(azimuthIndices));
    weights = exposureSec(selected);
    centerDeg = rad2deg(angle(sum(weights .* exp(1i * anglesRad))));
end

function params = writeSyntheticSession(fixtureRoot, trialSpecs, trialBoundaries, ...
        cameraTimes, rotationsDeg, positionsMm, spikeTimes, spikeClusters)
    calibPath = fullfile(fixtureRoot, 'synthetic.calib');
    motiveCsvPath = fullfile(fixtureRoot, 'synthetic.csv');
    cameraFrameTimesPath = fullfile(fixtureRoot, 'camera_frame_times.npy');
    onListTimesPath = fullfile(fixtureRoot, 'on_list_times.npy');
    stimulusMatPath = fullfile(fixtureRoot, 'stimulus.mat');
    spikeTimePath = fullfile(fixtureRoot, 'spike_times.npy');
    spikeClusterPath = fullfile(fixtureRoot, 'spike_clusters.npy');
    clusterInfoPath = fullfile(fixtureRoot, 'cluster_KSLabel.tsv');
    rfmapOutputPath = fullfile(fixtureRoot, 'synthetic.rfmap');

    writeCalibration(calibPath);
    writeMotiveCsv(motiveCsvPath, cameraTimes, rotationsDeg, positionsMm);
    writeNpy(cameraFrameTimesPath, double(cameraTimes), '<f8');
    writeNpy(onListTimesPath, double(trialBoundaries), '<f8');
    writeNpy(spikeTimePath, double(spikeTimes), '<f8');
    writeNpy(spikeClusterPath, int32(spikeClusters), '<i4');
    writeClusterInfo(clusterInfoPath);

    trials = repmat(struct('Square_PositionX', 0, 'Square_PositionY', 0, ...
        'Square_Size', 0, 'Square_Luminance', 1), numel(trialSpecs), 1);
    for trialIndex = 1:numel(trialSpecs)
        trials(trialIndex).Square_PositionX = trialSpecs(trialIndex).x;
        trials(trialIndex).Square_PositionY = trialSpecs(trialIndex).y;
        trials(trialIndex).Square_Size = trialSpecs(trialIndex).size;
        trials(trialIndex).Square_Luminance = trialSpecs(trialIndex).luminance;
    end
    save(stimulusMatPath, 'trials');

    params = struct;
    params.calibPath = calibPath;
    params.motiveCsvPath = motiveCsvPath;
    params.cameraFrameTimesPath = cameraFrameTimesPath;
    params.onListTimesPath = onListTimesPath;
    params.stimulusMatPath = stimulusMatPath;
    params.spikeTimePath = spikeTimePath;
    params.spikeClusterPath = spikeClusterPath;
    params.clusterInfoPath = clusterInfoPath;
    params.rfmapOutputPath = rfmapOutputPath;
    params.onlyReadGoodUnits = true;
    params.VSTimeWindow = [0 0.01];
    params.timeBinSec = 0.01;
    params.azimuthEdgesDeg = -180:1:180;
    params.elevationEdgesDeg = -90:1:90;
    params.sourceScreenSizePix = [960 240];
end

function writeCalibration(calibPath)
    calibration = struct;
    calibration.schema_version = 'rf-calib-1.0';
    calibration.rigid_body_name = 'hp4';
    calibration.world_up_axis = 'Z';
    calibration.video_to_motive_frame = struct( ...
        'anchors_video_frame', [0 1], 'anchors_motive_frame', [0 1], ...
        'scale', 1, 'offset', 0);
    calibration.world_to_video_projection = [1000 0 640 0; 0 -1000 512 0; 0 0 1 1000];
    calibration.screen = struct( ...
        'bottom_center_xyz_mm', [0 0 0], ...
        'axis_unit', [0 0 1], ...
        'radius_mm', 1000, ...
        'height_mm', 2000, ...
        'zero_direction_unit', [1 0 0], ...
        'x_direction_sign', 1);
    calibration.head = struct( ...
        'forward_local_unit', [1 0 0], ...
        'up_local_unit', [0 0 1], ...
        'viewpoint_model', 'rigid_body_origin', ...
        'eye_offset_local_mm', [0 0 0]);
    calibration.qa = struct;

    fileId = fopen(calibPath, 'w');
    fprintf(fileId, '%s', jsonencode(calibration));
    fclose(fileId);
end

function writeMotiveCsv(csvPath, cameraTimes, rotationsDeg, positionsMm)
    fileId = fopen(csvPath, 'w');
    fprintf(fileId, ['Format Version,1.25,Take Name,Synthetic,Capture Frame Rate,20,' ...
        'Export Frame Rate,20,Rotation Type,XYZ,Length Units,Millimeters,' ...
        'Coordinate Space,Global\n\n']);
    fprintf(fileId, [',Type,Rigid Body,Rigid Body,Rigid Body,Rigid Body,' ...
        'Rigid Body,Rigid Body,Rigid Body,Rigid Body,Rigid Body,Rigid Body,' ...
        'Rigid Body,Rigid Body\n']);
    fprintf(fileId, [',Name,dummy,dummy,dummy,dummy,dummy,dummy,' ...
        'hp4,hp4,hp4,hp4,hp4,hp4\n']);
    fprintf(fileId, ',ID,2,2,2,2,2,2,1,1,1,1,1,1\n');
    fprintf(fileId, ',Parent,,,,,,,,,,,,\n');
    fprintf(fileId, [',,Rotation,Rotation,Rotation,Position,Position,Position,' ...
        'Rotation,Rotation,Rotation,Position,Position,Position\n']);
    fprintf(fileId, 'Frame,Time (Seconds),X,Y,Z,X,Y,Z,X,Y,Z,X,Y,Z\n');
    for rowIndex = 1:numel(cameraTimes)
        fprintf(fileId, [ ...
            '%d,%.12g,90,0,0,5000,5000,5000,' ...
            '%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n'], ...
            rowIndex - 1, cameraTimes(rowIndex), ...
            rotationsDeg(rowIndex, :), positionsMm(rowIndex, :));
    end
    fclose(fileId);
end

function writeClusterInfo(clusterInfoPath)
    fileId = fopen(clusterInfoPath, 'w');
    fprintf(fileId, 'cluster_id\tKSLabel\n1\tgood\n');
    fclose(fileId);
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
