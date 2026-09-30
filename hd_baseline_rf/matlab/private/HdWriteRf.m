function HdWriteRf(outputDir,tag,counts,unitPool,x,y,timeEdges,occupancy,presentations,baseline,responseUnits)
    payload = struct;
    payload.responseUnits = responseUnits;
    payload.responseNormalization = 'none';
    payload.spikeCountDefinition = 'each_qualifying_trial_contributes_once_per_final_spatial_bin';
    payload.occupancyTimeDefinition = 'sum_of_qualifying_trial_durations_per_final_spatial_bin';
    payload.unitsSpikeCounts = counts;
    payload.unitsSpikeCountsSize = [numel(unitPool) numel(y) numel(x) numel(timeEdges)-1];
    payload.unitPool = unitPool;
    payload.xPositions = x;
    payload.yPositions = y;
    payload.timeBinEdges = timeEdges;
    payload.timeWindowMs = timeEdges([1 end])*1000;
    payload.timeBinWidthMs = diff(timeEdges(1:2))*1000;
    payload.VSTimeWindow = timeEdges([1 end]);
    payload.occupancyTimeSec = occupancy;
    payload.occupancyTimeSecSize = [numel(y) numel(x)];
    payload.stimulusPresentationCounts = presentations;
    payload.stimulusPresentationCountsSize = [numel(y) numel(x)];
    payload.baselineCorrection = baseline;
    payload.baselineCorrection.enabled = strcmp(responseUnits,'baseline_subtracted_spike_count');
    payload.rateDefinition = 'sum_response_divided_by_presentation_count_times_selected_window_seconds';
    name = ['regular_260827_10free_moving_' tag];
    fid = fopen(fullfile(outputDir,[name '.rfmap']),'w');
    fprintf(fid,'%s',jsonencode(payload)); fclose(fid);
    [u,r,c]=ndgrid(1:numel(unitPool),1:numel(y),1:numel(x));
    integrated = sum(counts,4);
    occupancyRows = repmat(occupancy(:).',numel(unitPool),1);
    T=table(unitPool(u(:)),r(:),c(:),integrated(:), ...
        occupancyRows(:), ...
        'VariableNames',{'unit_id','row','col','rf_value','occupancy_time_sec'});
    % MATLAB column-major flattening matches unit x y x x arrays.
    T.presentation_count = reshape(repmat(presentations(:).',numel(unitPool),1),[],1);
    T.mean_rate_hz = T.rf_value./(T.presentation_count*diff(timeEdges([1 end])));
    T.response_units = repmat(string(responseUnits),height(T),1);
    writetable(T,fullfile(outputDir,[name '.csv']));
end
