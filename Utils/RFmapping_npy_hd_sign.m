function signToClockwise = RFmapping_npy_hd_sign(hdOffsetPix)
    % New NPYs contain clockwise screen pixels. Identify older exports by
    % the float64 pixel values, independently of the NPY header or shape.
    persistent archived
    if isempty(archived)
        archived = readtable(fullfile(fileparts(mfilename('fullpath')), ...
            'RFmapping_legacy_hd.tsv'), 'FileType', 'text', 'Delimiter', '\t', ...
            'TextType', 'string');
    end
    hash = java.security.MessageDigest.getInstance('SHA-256');
    hash.update(typecast(hdOffsetPix(:), 'uint8'));
    digest = lower(reshape(dec2hex(typecast(hash.digest(), 'uint8'), 2).', 1, []));
    index = find(archived.sha256 == string(digest), 1);
    if isempty(index)
        signToClockwise = 1;
    elseif archived.sourceConvention(index) == "counterclockwise"
        signToClockwise = -1;
    else
        error('RFmapping:NoTrialHD', ...
            '%s %s HD NPY repeats a calibration measurement outside the RF recording.', ...
            archived.mouse(index), archived.session(index));
    end
end
