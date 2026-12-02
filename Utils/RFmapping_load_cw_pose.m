function pose = RFmapping_load_cw_pose(base_dir, sessionID, trials, useHeadXY)
    pose = load(fullfile(base_dir, 'data', 'rf_pose_cw.mat'));
    assert(pose.formatVersion == 1 && strcmp(pose.convention, 'clockwise_hd_rf_v1') && ...
        strcmp(pose.sessionId, sessionID), 'Expected this session''s clockwise RF pose.');
    assert(isequal(pose.stimulusCenterDeg, [trials.Square_PositionX].') && ...
        isequal(pose.stimulusHeightDeg, [trials.Square_PositionY].') && ...
        isequal(pose.stimulusWidthDeg, [trials.Square_Size].') && ...
        isequal(pose.stimulusLuminance, [trials.Square_Luminance].'), ...
        'RF pose must match the complete stimulus sequence in acquisition order.');
    assert(numel(pose.trialOnset) == numel(trials) && ...
        all(diff(pose.trialOnset) > 0) && all(pose.trialDuration > 0), ...
        'RF pose requires one increasing ADC onset and duration per presentation.');
    if useHeadXY
        assert(isfield(pose, 'headXYvs'), 'RFmapping:MissingHeadXYvs', ...
            'Free-moving RF requires headXYvs. Add it with RF.clockwise_pose.add_head_xy_to_pose.');
        % Head XY is centered on the cylinder, with axes toward VS 0 and VS +90.
        edges = pose.stimulusCenterDeg + pose.stimulusWidthDeg .* [-0.5, 0.5];
        ego = bearing(pose.headXYvs(:, 1), pose.headXYvs(:, 2), ...
            pose.screenRadius, pose.hdClockwiseDeg, edges);
        pose.egoWidthDeg = mod(ego(:, 2) - ego(:, 1), 360);
        pose.egoCenterDeg = mod(ego(:, 1) + pose.egoWidthDeg / 2 + 180, 360) - 180;
        pose.convention = 'clockwise_onset_head_xy_bearing';
    else
        % At the cylinder center both edges rotate equally, so the width is unchanged.
        pose.egoCenterDeg = mod(pose.stimulusCenterDeg - pose.hdClockwiseDeg + 180, 360) - 180;
        pose.egoWidthDeg = pose.stimulusWidthDeg;
        pose.convention = 'clockwise_onset_vs_minus_hd';
    end
    pose.egoCenterDeg(~pose.trialValid) = NaN;
    pose.egoWidthDeg(~pose.trialValid) = NaN;
end
