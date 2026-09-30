function counts = HdBaselineSpikeCounts(spikes, segments)
    index = discretize(spikes, [segments.starts; segments.stops(end)]);
    valid = ~isnan(index);
    valid(valid) = spikes(valid) < segments.stops(index(valid));
    counts = accumarray(segments.hdBin(index(valid)), 1, [segments.binCount 1]);
end
