function test_group_spike_times
    % Curated IDs, nonchronological samples, and silent units retain their order.
    clusters = [5; 1; 5; -2; 1; 9];
    times = [8; 2; 6; 4; 1; 9];
    units = [5; 9; 1; 3];
    grouped = RFmapping_group_spike_times(times, clusters, units);
    assert(isequal(grouped, {[8; 6]; 9; [2; 1]; zeros(0, 1)}));
    assert(isequal(RFmapping_group_spike_times(times.', clusters.', units.'), grouped));
    assert(isempty(RFmapping_group_spike_times(times, clusters, [])));
    assert(isequal(RFmapping_group_spike_times([], [], [1; 2]), {zeros(0, 1); zeros(0, 1)}));
end
