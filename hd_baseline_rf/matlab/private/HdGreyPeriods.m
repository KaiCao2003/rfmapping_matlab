function periods = HdGreyPeriods(luminance, edges, settlingSec)
    starts = [1; find(diff(luminance(:)) ~= 0) + 1];
    stops = [starts(2:end); numel(luminance) + 1];
    isGrey = luminance(starts) == 0.5;
    periods = [edges(starts(isGrey)) + settlingSec, edges(stops(isGrey))];
    assert(all(periods(:,2) > periods(:,1)));
end
