function counts = HdTrialSpikeCounts(spikes, eventTimes, timeEdges)
% Counts on [left,right), including repeated timestamps and overlapping trials.
    counts = zeros(numel(eventTimes),numel(timeEdges)-1);
    if isempty(spikes)
        return;
    end
    [uniqueSpikes,~,group] = unique(spikes(:));
    cumulative = [0; cumsum(accumarray(group,1))];
    % Right-included query intervals give the number of spikes STRICTLY before each edge.
    rank = discretize(eventTimes(:) + timeEdges(:).', ...
        [-Inf; uniqueSpikes; Inf], 'IncludedEdge', 'right');
    counts = diff(reshape(cumulative(rank),size(rank)),1,2);
end
