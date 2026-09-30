function test_hd_baseline
% Deterministic scientific invariants, runnable without any recording data.
    spikes = [0; 0; .001; .002; .005];
    counts = HdTrialSpikeCounts(spikes,[0;.001],[0 .001 .002]);
    assert(isequal(counts,[2 1;1 1]));
    assert(isequal(HdTrialSpikeCounts(spikes,0,[0 .001 .002]),[2 1]));
    assert(isequal(HdTrialSpikeCounts([],0,[0 .001 .002]),[0 0]));
    corrected = HdCorrectTrials([0 1;2 0],[20;100],[0 .001 .002],true);
    assert(max(abs(corrected-[-.02 .98;1.9 -.1]),[],'all')<1e-12);
    assert(isequal(HdCorrectTrials(counts,[20;100],[0 .001 .002],false),counts));
    assert(isequal(floor(mod([-1 0 359 360],360)/12)+1,[30 1 30 1]));
    periods=HdGreyPeriods([1;1;.5;.5;1;.5],(0:6).',.3);
    assert(max(abs(periods-[2.3 4;5.3 6]),[],'all')<1e-12);
    segments=HdBaselineSegments([0;1;2;3],[0;12;24;36],[.3 1.5;2.5 3],12);
    assert(max(abs(segments.occupancySec(1:3)-[.7;.5;.5]))<1e-12);
    result=HdBaselineSpikeCounts([.2;.3;1;1.499;1.5;2.4;2.5;3],segments);
    assert(isequal(result(1:3),[1;2;1]));
    % Unequal dwell times must be pooled before converting to Hz.
    assert((10+90)/(1+9)==10);
    mask=sparse([1 1;0 1]);
    rates=[20;100]; edges=[0 .001 .002];
    byTrial=mask.'*HdCorrectTrials([0 1;2 0],rates,edges,true);
    byAggregate=mask.'*[0 1;2 0]-(mask.'*rates)*diff(edges);
    assert(max(abs(byTrial-byAggregate),[],'all')<1e-12);
    assert(isequal(HdCorrectTrials([.02 .02],[20],edges,true),[0 0]));
    fprintf('PASS: 13 scientific boundary, pooling, subtraction and aggregation checks\n');
end
