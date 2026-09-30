function corrected = HdCorrectTrials(counts, baselineHz, timeEdges, enabled)
    if enabled
        corrected = counts - baselineHz(:) * diff(timeEdges(:).');
    else
        corrected = counts;
    end
end
