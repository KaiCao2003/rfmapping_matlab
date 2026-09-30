function segments = HdBaselineSegments(cameraTime, hdDeg, periods, binWidthDeg)
% Piecewise-constant frame HD. Clip BOTH spike support and dwell time to periods.
    starts = cell(size(periods,1),1);
    stops = starts;
    bins = starts;
    for i = 1:size(periods,1)
        rows = find(cameraTime(1:end-1) < periods(i,2) & cameraTime(2:end) > periods(i,1));
        starts{i} = max(cameraTime(rows), periods(i,1));
        stops{i} = min(cameraTime(rows+1), periods(i,2));
        bins{i} = floor(mod(hdDeg(rows),360) / binWidthDeg) + 1;
    end
    segments.starts = vertcat(starts{:});
    segments.stops = vertcat(stops{:});
    segments.hdBin = vertcat(bins{:});
    segments.binCount = 360 / binWidthDeg;
    assert(all(segments.stops > segments.starts));
    assert(all(segments.starts(2:end) >= segments.stops(1:end-1)));
    segments.occupancySec = accumarray(segments.hdBin, ...
        segments.stops - segments.starts, [segments.binCount 1]);
end
