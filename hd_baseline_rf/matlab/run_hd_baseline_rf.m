function outputDir = run_hd_baseline_rf(params)
% Isolated analysis. All inputs are read-only; every run gets a fresh directory.
    assert(isequal(params.baselineSessions,[9 10]) && params.session==10);
    assert(mod(360,params.hdBinWidthDeg)==0);
    sessionDir = fullfile(params.dataRoot,[params.date '_10']);
    outputDir = fullfile(params.outputRoot,params.runId);
    assert(~isfolder(outputDir),'Use a new runId: this output directory already exists.');
    mkdir(outputDir);
    diary(fullfile(outputDir,'analysis.log'));
    diaryCleanup = onCleanup(@() diary('off'));
    trials = load(fullfile(sessionDir,[params.date '.mat'])).trials;
    trialEdges = double(readNPY(fullfile(sessionDir,'data','on_list_times.npy')));
    onsetHdPix = double(readNPY(fullfile(sessionDir,'data','hd_trials_times.npy')));
    positionXY = double(readNPY(fullfile(sessionDir,'data','position_trials_time.npy')));
    calibration = jsondecode(fileread(fullfile(sessionDir,[params.date '.calib'])));
    nTrials = numel(trials);
    assert(numel(trialEdges)==nTrials+1 && numel(onsetHdPix)==nTrials);
    assert(isequal(size(positionXY),[nTrials 2]) && all(isfinite(positionXY),'all'));
    assert(all(diff(trialEdges)>0));
    luminance = double([trials.Square_Luminance].');
    greyPeriods = HdGreyPeriods(luminance,trialEdges,params.greySettlingSec);
    cameras = cell(1,2); segments = cell(1,2); spikes = cell(1,2);
    sourceOccupancySec = zeros(360/params.hdBinWidthDeg,2);
    for j=1:2
        sid = params.baselineSessions(j);
        folder = fullfile(params.dataRoot,sprintf('%s_%d',params.date,sid));
        cameras{j} = HdCameraFrames(folder,calibration.screen_center,params);
        if sid==9
            periods = cameras{j}.supportSec;
        else
            periods = greyPeriods;
        end
        segments{j} = HdBaselineSegments(cameras{j}.time,cameras{j}.hdDeg,periods,params.hdBinWidthDeg);
        sourceOccupancySec(:,j) = segments{j}.occupancySec;
        spikes{j} = HdReadSpikes(folder,sid,params.probe);
        fprintf('Session %d: %d complete frame intervals; baseline %.6f seconds\n', ...
            sid,cameras{j}.completeIntervalCount,sum(sourceOccupancySec(:,j)));
    end
    assert(isequal(spikes{1}.labels,spikes{2}.labels),'Unit labels differ across sessions.');
    pxPerDeg = params.screenWidthPix/params.screenDeg;
    onsetHdDeg = mod(onsetHdPix/pxPerDeg,360);
    reconstructed = mod(rad2deg(interp1(cameras{2}.time, ...
        unwrap(deg2rad(cameras{2}.hdDeg)),trialEdges(1:end-1))),360);
    hdErrorDeg = abs(mod(reconstructed-onsetHdDeg+180,360)-180);
    assert(all(isfinite(hdErrorDeg)) && max(hdErrorDeg)<1e-3,'Onset HD convention did not reproduce.');
    fprintf('Maximum onset HD reproduction error: %.9g degrees\n',max(hdErrorDeg));
    hdEdgesDeg = 0:params.hdBinWidthDeg:360;
    onsetHdBin = floor(onsetHdDeg/params.hdBinWidthDeg)+1;
    pooledOccupancySec = sum(sourceOccupancySec,2);
    assert(all(pooledOccupancySec>0),'Every queried HD bin needs measured baseline exposure.');
    unitPool = unique(spikes{2}.cluster);
    if params.onlyGoodUnits
        unitPool = intersect(unitPool,spikes{2}.labels.cluster_id(strcmp(spikes{2}.labels.KSLabel,'good')));
    end
    nUnits = numel(unitPool); nHd = numel(hdEdgesDeg)-1;
    baselineHz = zeros(nUnits,nHd); sourceSpikeCounts = zeros(nUnits,nHd,2);
    for u=1:nUnits
        for j=1:2
            s = spikes{j}.time(spikes{j}.cluster==unitPool(u));
            sourceSpikeCounts(u,:,j) = HdBaselineSpikeCounts(s,segments{j});
        end
        baselineHz(u,:) = sum(sourceSpikeCounts(u,:,:),3)./pooledOccupancySec.';
    end
    trialBaselineHz = baselineHz(:,onsetHdBin);

    % Preserve the existing RF bearing conversion and Boolean coverage mask.
    hdWorld = onsetHdPix/pxPerDeg + calibration.screen_center;
    centers = [trials.Square_PositionX].'; widths = [trials.Square_Size].';
    left = -bearing(positionXY(:,1),positionXY(:,2),calibration.screen_diamter/2, ...
        hdWorld,calibration.screen_center-(centers-widths/2));
    right = -bearing(positionXY(:,1),positionXY(:,2),calibration.screen_diamter/2, ...
        hdWorld,calibration.screen_center-(centers+widths/2));
    egoWidth = mod(right-left,360);
    VisStim.PosX = (left+egoWidth/2+params.screenDeg/2)*pxPerDeg;
    VisStim.PosY = [trials.Square_PositionY].';
    VisStim.Lum = luminance;
    VisStim.duration = diff(trialEdges);
    yPositions = unique(VisStim.PosY); nY = numel(yPositions);
    mask = RFmapping_trial_spatial_mask(VisStim,0:params.screenWidthPix-1, ...
        yPositions,true,false,egoWidth*pxPerDeg,[],params.screenWidthPix,1);
    if params.fineResolution
        xPositions = 0:params.screenWidthPix-1;
    else
        sizeDeg = trials(1).Square_Size;
        assert(all(widths==sizeDeg));
        nX = params.screenDeg/sizeDeg;
        mask = RFmapping_coarsen_trial_spatial_mask(mask,nY,params.screenWidthPix,params.screenWidthPix/nX);
        xPositions = -params.screenDeg/2+sizeDeg/2+(0:nX-1)*sizeDeg;
    end
    nX = numel(xPositions);
    occupancyTimeSec = reshape(VisStim.duration.'*mask,nY,nX);
    stimulusPresentationCounts = reshape(full(sum(mask,1)),nY,nX);
    nBins = round(diff(params.timeWindowSec)/params.timeBinSec);
    timeEdges = linspace(params.timeWindowSec(1),params.timeWindowSec(2),nBins+1);
    assert(abs(diff(params.timeWindowSec)-nBins*params.timeBinSec)<1e-12);
    rawCounts = zeros(nUnits,nY,nX,nBins);
    correctedCounts = rawCounts;
    onTrials = find(luminance==1);
    onMask = mask(onTrials,:);
    maxAggregationError = 0;
    for u=1:nUnits
        s = spikes{2}.time(spikes{2}.cluster==unitPool(u));
        trialCounts = HdTrialSpikeCounts(s,trialEdges(onTrials),timeEdges);
        correctedTrialCounts = HdCorrectTrials(trialCounts,trialBaselineHz(u,onTrials),timeEdges,params.subtractBaseline);
        raw = full(onMask.'*trialCounts);
        corrected = full(onMask.'*correctedTrialCounts);
        expected = raw;
        if params.subtractBaseline
            expected = expected-(onMask.'*trialBaselineHz(u,onTrials).')*diff(timeEdges);
        end
        maxAggregationError = max(maxAggregationError,max(abs(expected-corrected),[],'all'));
        rawCounts(u,:,:,:) = reshape(raw,1,nY,nX,nBins);
        correctedCounts(u,:,:,:) = reshape(corrected,1,nY,nX,nBins);
        fprintf('Unit %d (%d/%d)\n',unitPool(u),u,nUnits);
    end
    assert(maxAggregationError<1e-8);
    metadata = struct('method','onset_hd_histogram_subtraction', ...
        'backgroundDefinition','mixed_background_session9_plus_session10_late_grey', ...
        'sourceSessions',params.baselineSessions,'hdBinWidthDeg',params.hdBinWidthDeg, ...
        'greySettlingSec',params.greySettlingSec,'hdLookup','trial_onset', ...
        'hdFrameAssignment','piecewise_constant_on_complete_camera_midpoint_intervals', ...
        'calibrationZeroDeg',calibration.screen_center,'enabled',params.subtractBaseline);
    HdWriteRf(outputDir,'raw',rawCounts,unitPool,xPositions,yPositions,timeEdges, ...
        occupancyTimeSec,stimulusPresentationCounts,metadata,'spike_count');
    correctedUnits = 'baseline_subtracted_spike_count';
    if ~params.subtractBaseline
        correctedUnits = 'spike_count';
    end
    HdWriteRf(outputDir,'hd_baseline_s9_s10',correctedCounts,unitPool,xPositions,yPositions,timeEdges, ...
        occupancyTimeSec,stimulusPresentationCounts,metadata,correctedUnits);
    save(fullfile(outputDir,'baseline_audit.mat'),'params','unitPool','baselineHz','trialBaselineHz', ...
        'hdEdgesDeg','sourceSpikeCounts','sourceOccupancySec','pooledOccupancySec', ...
        'onsetHdDeg','onsetHdBin','trialEdges','luminance','greyPeriods','hdErrorDeg', ...
        'stimulusPresentationCounts','occupancyTimeSec','maxAggregationError','-v7');
    summary = struct('runId',params.runId,'units',nUnits,'onTrials',numel(onTrials), ...
        'greyBlocks',size(greyPeriods,1),'baselineSecondsBySession',sum(sourceOccupancySec,1), ...
        'minimumHdOccupancySec',min(pooledOccupancySec),'maximumOnsetHdErrorDeg',max(hdErrorDeg), ...
        'maximumAggregationError',maxAggregationError,'correctedMinimum',min(correctedCounts,[],'all'), ...
        'correctedMaximum',max(correctedCounts,[],'all'),'negativeBinFraction',mean(correctedCounts<0,'all'), ...
        'metadata',metadata);
    fid=fopen(fullfile(outputDir,'summary.json'),'w');fprintf(fid,'%s\n',jsonencode(summary,PrettyPrint=true));fclose(fid);
    fprintf('OUTPUT_DIR=%s\n',outputDir);
end
