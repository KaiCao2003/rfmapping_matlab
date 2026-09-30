function spikes = HdReadSpikes(sessionDir, session, probe)
    folder = fullfile(sessionDir,'kilosort',['Probe' probe],sprintf('kilosort_%d',session));
    spikes.time = double(readNPY(fullfile(sessionDir,'data',['probe' probe],'adc_spike_time.npy')));
    spikes.cluster = readNPY(fullfile(folder,'spike_clusters.npy'));
    spikes.labels = readtable(fullfile(folder,'cluster_KSLabel.tsv'),'FileType','text','Delimiter','\t');
    assert(numel(spikes.time) == numel(spikes.cluster));
    assert(all(isfinite(spikes.time)) && all(diff(spikes.time)>=0));
end
