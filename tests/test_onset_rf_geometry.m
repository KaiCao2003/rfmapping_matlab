function test_onset_rf_geometry
    root = tempname;
    mkdir(fullfile(root, 'data'));
    cleanup = onCleanup(@() rmdir(root, 's')); %#ok<NASGU>
    sessionID = 'test_1';
    pose = struct('formatVersion', 1, 'convention', 'clockwise_hd_rf_v1', ...
        'sessionId', sessionID, 'stimulusCenterDeg', [170; 45; 45; 45], ...
        'stimulusWidthDeg', [12; 90; 90; 90], 'stimulusHeightDeg', zeros(4,1), ...
        'stimulusLuminance', ones(4,1), 'trialOnset', (0:3)' / 10, ...
        'trialDuration', ones(4,1) / 10, 'trialValid', logical([1; 1; 0; 1]), ...
        'hdClockwiseDeg', [350; 30; 30; 30], 'screenRadius', 2);
    trials = struct('Square_PositionX', num2cell(pose.stimulusCenterDeg), ...
        'Square_PositionY', num2cell(pose.stimulusHeightDeg), ...
        'Square_Size', num2cell(pose.stimulusWidthDeg), ...
        'Square_Luminance', num2cell(pose.stimulusLuminance));
    file = fullfile(root, 'data', 'rf_pose_cw.mat');
    save(file, '-struct', 'pose');

    rot = RFmapping_load_cw_pose(root, sessionID, trials, false);
    assert(isequaln(rot.egoCenterDeg, [-180; 15; NaN; 15]));
    assert(isequaln(rot.egoWidthDeg, [12; 90; NaN; 90]));
    assert(strcmp(rot.convention, 'clockwise_onset_vs_minus_hd'));

    missingXY = false;
    try
        RFmapping_load_cw_pose(root, sessionID, trials, true);
    catch err
        missingXY = strcmp(err.identifier, 'RFmapping:MissingHeadXYvs');
    end
    assert(missingXY, 'An old FM pose must identify the missing head measurement.');

    pose.headXYvs = [0 0; 0 1; 0 1; NaN NaN];
    % Stale cached geometry must have no influence on the new map.
    pose.egoCenterDeg = ones(4,1);
    pose.egoWidthDeg = ones(4,1);
    save(file, '-struct', 'pose');
    fm = RFmapping_load_cw_pose(root, sessionID, trials, true);
    % At the second onset the edge vectors are (2,-1) and (0,1) in VS axes.
    left = atan2d(-1, 2) - 30;
    right = 90 - 30;
    assert(abs(mod(fm.egoCenterDeg(1) + 360, 360) - 180) < 1e-10);
    assert(abs(fm.egoWidthDeg(1) - 12) < 1e-10);
    assert(abs(fm.egoCenterDeg(2) - (left + right)/2) < 1e-10);
    assert(abs(fm.egoWidthDeg(2) - (right - left)) < 1e-10);
    assert(all(isnan(fm.egoCenterDeg(3:4))) && all(isnan(fm.egoWidthDeg(3:4))));
    assert(strcmp(fm.convention, 'clockwise_onset_head_xy_bearing'));
end
