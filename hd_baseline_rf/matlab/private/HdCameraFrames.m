function camera = HdCameraFrames(sessionDir, calibrationZeroDeg, params)
% Match the complete low-interval midpoint convention of matlab.ipynb.
    folder = fullfile(sessionDir, params.date, 'Record Node 102', ...
        'experiment1', 'recording1', 'continuous', 'OneBox-107.OneBox-ADC');
    timestamps = double(readNPY(fullfile(folder, 'timestamps.npy')));
    sampleCount = numel(timestamps);
    adc = memmapfile(fullfile(folder, 'continuous.dat'), 'Format', ...
        {'int16', [params.adcChannelCount sampleCount], 'samples'}, 'Writable', false);
    high = adc.Data.samples(params.cameraChannel, :).'>params.cameraThreshold;
    transitions = diff([false; high; false]);
    rising = find(transitions == 1);
    falling = find(transitions == -1);
    assert(~high(1) && ~high(end), 'Session camera stream must start/end outside a pulse.');
    assert(numel(rising) == numel(falling));
    payload = jsondecode(fileread(fullfile(sessionDir, 'data', 'processed', 'head_direction.json')));
    frames = payload.(params.rigidBody).frames(:);
    rawHd = double(payload.(params.rigidBody).head_direction_deg(:));
    assert(isequal(frames, (0:numel(frames)-1).'));
    assert(numel(rawHd) == numel(rising), 'Every Motive frame must have a camera pulse.');
    % A complete low interval follows pulse i and ends at pulse i+1.
    camera.time = (timestamps(falling(1:end-1)) + timestamps(rising(2:end))) / 2;
    camera.hdDeg = mod(rawHd(1:end-1) - calibrationZeroDeg, 360);
    assert(all(isfinite(camera.hdDeg)) && all(isfinite(camera.time)));
    assert(all(diff(camera.time) > 0 & diff(camera.time) < 2/120));
    camera.frameCount = numel(rawHd);
    camera.completeIntervalCount = numel(camera.time);
    camera.supportSec = [camera.time(1) camera.time(end)];
end
