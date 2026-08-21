function tests = test_RFmapping_fm_runner
    tests = functiontests(localfunctions);
end

function testRunnerHasOnlyExplicitFreeMovingInputs(testCase)
    repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
    runnerText = fileread(fullfile(repositoryRoot, 'RFmapping_fm.m'));

    requiredFields = ["calibPath", "motiveCsvPath", ...
        "cameraFrameTimesPath", "onListTimesPath", "stimulusMatPath", ...
        "spikeTimePath", "spikeClusterPath", "clusterInfoPath", ...
        "rfmapOutputPath", "VSTimeWindow", "timeBinSec", ...
        "azimuthEdgesDeg", "elevationEdgesDeg", "sourceScreenSizePix"];
    for fieldName = requiredFields
        testCase.verifySubstring(runnerText, "params." + fieldName);
    end

    removedFlags = ["isBackgroundMoving", "isAllocentricPixelBins", ...
        "isRotation", "rotationOffsetSign", "isFineResolution", ...
        "isUseRealCoordinate", "saveinjson", "hd_trials_times.npy", ...
        "cameraPulseDataPath", "cameraPulseTimestampsPath", ...
        "cameraPulseChannelCount", "cameraPulseChannelIndex", ...
        "cameraPulseThreshold"];
    for flagName = removedFlags
        testCase.verifyFalse(contains(runnerText, flagName));
    end

    testCase.verifySubstring(runnerText, 'RFmapping_core_fm(params)');
end

function testRunnerBuildsPathsFromTheSessionBlock(testCase)
    repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
    runnerText = fileread(fullfile(repositoryRoot, 'RFmapping_fm.m'));

    sessionFields = ["base_dir", "date", "session", "probe"];
    for fieldName = sessionFields
        testCase.verifySubstring(runnerText, "params." + fieldName);
    end

    testCase.verifySubstring(runnerText, ...
        "sessionDir = fullfile(params.base_dir, params.date, sessionID)");
    testCase.verifySubstring(runnerText, ...
        "['kilosort', sessionSuffix]");
    testCase.verifySubstring(runnerText, ...
        "fullfile(sessionDir, 'data', 'rfmapping_fm', 'good'");
    testCase.verifyEqual(count(runnerText, ...
        '/mnt/senzailab/Kai/#Recording/m18/'), 1);
end
