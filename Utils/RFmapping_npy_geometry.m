function pose = RFmapping_npy_geometry(dataDir, trials, trialEdges, pxPerDeg, calibrationFile)
    n = numel(trials);
    assert(isvector(trialEdges) && numel(trialEdges) == n + 1 && ...
        all(isfinite(trialEdges(:))) && all(diff(trialEdges(:)) > 0), ...
        'RFmapping:InvalidTrialClock', ...
        'on_list_times.npy must have one ordered ADC onset per VS trial plus the final end.');

    hdFile = fullfile(dataDir, 'hd_trials_times.npy');
    assert(isfile(hdFile), 'RFmapping:MissingTrialHD', 'Missing %s.', hdFile);
    hdOffsetPix = double(readNPY(hdFile));
    assert(isvector(hdOffsetPix) && numel(hdOffsetPix) == n, ...
        'RFmapping:InvalidTrialHD', 'hd_trials_times.npy must have one offset per VS trial.');
    hdOffsetPix = hdOffsetPix(:);
    pose.hdToClockwiseSign = RFmapping_npy_hd_sign(hdOffsetPix);
    hdDeg = pose.hdToClockwiseSign * hdOffsetPix / pxPerDeg;
    center = [trials.Square_PositionX].';
    width = [trials.Square_Size].';
    valid = isfinite(hdDeg);
    if isempty(calibrationFile)
        pose.egoCenterDeg = mod(center - hdDeg + 180, 360) - 180;
        pose.egoWidthDeg = width;
        pose.convention = 'npy_onset_vs_minus_clockwise_hd';
    else
        positionFile = fullfile(dataDir, 'position_trials_time.npy');
        assert(isfile(positionFile), 'RFmapping:MissingTrialXY', 'Missing %s.', positionFile);
        xy = double(readNPY(positionFile));
        assert(isequal(size(xy), [n 2]), 'RFmapping:InvalidTrialXY', ...
            'position_trials_time.npy must have one XY pair per VS trial.');
        calibration = readJson(calibrationFile);
        radius = calibration.screen_diamter / 2;
        assert(isscalar(radius) && isfinite(radius) && radius > 0, ...
            'RFmapping:InvalidScreenRadius', 'Expected a positive screen diameter.');
        % Stored positions are already centered. RF azimuth increases toward Motive -Y.
        valid = valid & hypot(xy(:, 1), xy(:, 2)) < radius;
        edges = center + width .* [-0.5, 0.5];
        ego = bearing(xy(:, 1), -xy(:, 2), radius, hdDeg, edges);
        pose.egoWidthDeg = mod(ego(:, 2) - ego(:, 1), 360);
        pose.egoCenterDeg = mod(ego(:, 1) + pose.egoWidthDeg / 2 + 180, 360) - 180;
        pose.convention = 'npy_onset_xy_clockwise_bearing';
    end
    pose.egoCenterDeg(~valid) = NaN;
    pose.egoWidthDeg(~valid) = NaN;
end
