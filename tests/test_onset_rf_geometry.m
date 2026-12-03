function test_onset_rf_geometry
    root = tempname;
    data = fullfile(root, 'm22', '261008', '261008_5', 'data');
    mkdir(data);
    cleanup = onCleanup(@() rmdir(root, 's'));
    trials = struct('Square_PositionX', num2cell([170; 45; 45; 45; 45]), ...
        'Square_Size', num2cell([12; 90; 90; 90; 90]));
    pxPerDeg = 960 / 360;
    hd = [350; 30; NaN; 30; 30] * pxPerDeg;
    edges = (0:5)' / 10;
    writeArray(fullfile(data, 'hd_trials_times.npy'), hd);
    rot = RFmapping_npy_geometry(data, trials, edges, pxPerDeg, '');
    assert(isequaln(rot.egoCenterDeg, [-180; 15; NaN; 15; 15]));
    assert(isequaln(rot.egoWidthDeg, [12; 90; NaN; 90; 90]));
    assert(rot.hdToClockwiseSign == 1);

    calibrationFile = fullfile(root, 'screen.calib');
    fid = fopen(calibrationFile, 'w');
    fprintf(fid, '{"screen_diamter":4,"screen_center":2.5}');
    fclose(fid);
    missingXY = false;
    try
        RFmapping_npy_geometry(data, trials, edges, pxPerDeg, calibrationFile);
    catch err
        missingXY = strcmp(err.identifier, 'RFmapping:MissingTrialXY');
    end
    assert(missingXY);

    % The two rays at trial 2 are (2,-1) and (0,1) in the clockwise VS axes.
    writeArray(fullfile(data, 'position_trials_time.npy'), ...
        [0 0; 0 -1; 0 0; NaN NaN; 3 0]);
    fm = RFmapping_npy_geometry(data, trials, edges, pxPerDeg, calibrationFile);
    left = atan2d(-1, 2) - 30;
    right = 90 - 30;
    assert(abs(mod(fm.egoCenterDeg(1) + 360, 360) - 180) < 1e-10);
    assert(abs(fm.egoWidthDeg(1) - 12) < 1e-10);
    assert(abs(fm.egoCenterDeg(2) - (left + right)/2) < 1e-10);
    assert(abs(fm.egoWidthDeg(2) - (right - left)) < 1e-10);
    assert(all(isnan(fm.egoCenterDeg(3:5))) && all(isnan(fm.egoWidthDeg(3:5))));

    % A real stationary HD is valid, and a malformed clock must never reorder VS trials.
    writeArray(fullfile(data, 'hd_trials_times.npy'), zeros(5, 1));
    fixed = RFmapping_npy_geometry(data, trials, edges, pxPerDeg, '');
    assert(isequal(fixed.egoCenterDeg, [trials.Square_PositionX].'));
    invalidClock = false;
    try
        RFmapping_npy_geometry(data, trials, edges([1 2 4 3 5 6]), pxPerDeg, '');
    catch err
        invalidClock = strcmp(err.identifier, 'RFmapping:InvalidTrialClock');
    end
    assert(invalidClock);

    writeArray(fullfile(data, 'hd_trials_times.npy'), zeros(4, 1));
    invalidHD = false;
    try
        RFmapping_npy_geometry(data, trials, edges, pxPerDeg, '');
    catch err
        invalidHD = strcmp(err.identifier, 'RFmapping:InvalidTrialHD');
    end
    assert(invalidHD);
end

function writeArray(path, values)
    % NumPy v1.0 array, column-major float64, for the native MATLAB reader.
    shape = sprintf('%d,', size(values));
    header = sprintf('{''descr'': ''<f8'', ''fortran_order'': True, ''shape'': (%s), }', shape);
    padding = mod(-(10 + numel(header) + 1), 64);
    header = [header repmat(' ', 1, padding) newline];
    fid = fopen(path, 'w', 'ieee-le');
    cleanup = onCleanup(@() fclose(fid));
    fwrite(fid, [147 uint8('NUMPY') 1 0], 'uint8');
    fwrite(fid, numel(header), 'uint16');
    fwrite(fid, header, 'char');
    fwrite(fid, values, 'double');
end
