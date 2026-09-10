%% Peak firing rate versus vertical-bar width: 260827_3
% Each row of peakFiringRateHz is one good cell. Widths are kept exact:
% a 12-degree trial is used only for 12 degrees, never for 3, 6, or 9.

clear
clc
close all

baseDir = '/Volumes/SenzaiLab/Kai/#Recording/m19/';
date = '260827';
session = '3';
probe = 'A';

barWidthsDeg = [3 6 9 12];
barCentersDeg = -174:12:174;

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'Utils'));

sessionID = [date, '_', session];
sessionDir = fullfile(baseDir, date, sessionID);
probeID = ['Probe', probe];
kilosortDir = fullfile(sessionDir, 'kilosort', probeID, ...
    ['kilosort_', session]);

trialsData = load(fullfile(sessionDir, [date, '.mat']), 'trials');
trials = trialsData.trials;
trialTimes = double(readNPY(fullfile(sessionDir, 'data', ...
    'on_list_times.npy')));
trialTimes = trialTimes(:);
trialDurationSec = diff(trialTimes);

spikeTimes = double(readNPY(fullfile(sessionDir, 'data', ...
    ['probe', probe], 'adc_spike_time.npy')));
spikeClusters = double(readNPY(fullfile(kilosortDir, ...
    'spike_clusters.npy')));
labels = readtable(fullfile(kilosortDir, 'cluster_KSLabel.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');
goodUnitIDs = double(labels.cluster_id(strcmp(string(labels.KSLabel), "good")));
unitIDs = intersect(unique(spikeClusters), goodUnitIDs);

trialWidth = double([trials.Square_Size]).';
trialCenter = double([trials.Square_PositionX]).';
trialLuminance = double([trials.Square_Luminance]).';

conditionMask = false(numel(trials), numel(barCentersDeg), ...
    numel(barWidthsDeg));
for widthIndex = 1:numel(barWidthsDeg)
    for centerIndex = 1:numel(barCentersDeg)
        conditionMask(:, centerIndex, widthIndex) = ...
            trialWidth == barWidthsDeg(widthIndex) & ...
            trialCenter == barCentersDeg(centerIndex) & ...
            trialLuminance == 1;
    end
end
assert(all(sum(conditionMask, 1) > 0, 'all'), ...
    'Every exact width-by-center ON-bar condition needs at least one trial.');

peakFiringRateHz = zeros(numel(unitIDs), numel(barWidthsDeg));
peakCenterDeg = zeros(numel(unitIDs), numel(barWidthsDeg));

for unitIndex = 1:numel(unitIDs)
    unitSpikes = spikeTimes(spikeClusters == unitIDs(unitIndex));
    spikesPerTrial = histcounts(unitSpikes, trialTimes).';

    unitPeakRate = zeros(1, numel(barWidthsDeg));
    unitPeakCenter = zeros(1, numel(barWidthsDeg));
    for widthIndex = 1:numel(barWidthsDeg)
        rateByCenterHz = zeros(numel(barCentersDeg), 1);
        for centerIndex = 1:numel(barCentersDeg)
            selectedTrials = conditionMask(:, centerIndex, widthIndex);
            rateByCenterHz(centerIndex) = sum(spikesPerTrial(selectedTrials)) / ...
                sum(trialDurationSec(selectedTrials));
        end
        [unitPeakRate(widthIndex), peakIndex] = max(rateByCenterHz);
        unitPeakCenter(widthIndex) = barCentersDeg(peakIndex);
    end

    peakFiringRateHz(unitIndex, :) = unitPeakRate;
    peakCenterDeg(unitIndex, :) = unitPeakCenter;
end

figureHandle = figure('Color', 'w', 'Units', 'centimeters', ...
    'Position', [23.336 4.3 13 13]);
axesHandle = axes('Parent', figureHandle);
hold(axesHandle, 'on');
plot(axesHandle, barWidthsDeg, peakFiringRateHz.', '-', ...
    'Color', [0.72 0.72 0.72], 'LineWidth', 0.8);
pointX = repmat(barWidthsDeg, numel(unitIDs), 1);
scatter(axesHandle, pointX(:), peakFiringRateHz(:), 16, ...
    'MarkerFaceColor', [0.12 0.12 0.12], ...
    'MarkerEdgeColor', [0.12 0.12 0.12]);

xlim(axesHandle, [1.5 13.5]);
xticks(axesHandle, barWidthsDeg);
xlabel(axesHandle, 'Bar width (deg)');
ylabel(axesHandle, 'Peak firing rate (Hz)');
title(axesHandle, sprintf('%s %s | ON bars | n = %d cells', ...
    sessionID, probeID, numel(unitIDs)), 'Interpreter', 'none');
box(axesHandle, 'off');
axesHandle.TickDir = 'out';
axesHandle.YGrid = 'on';
axesHandle.GridAlpha = 0.12;
axesHandle.YLim(1) = 0;

outputDir = fullfile(sessionDir, 'data', 'rfmapping', 'good', ...
    'bar_width_comparison', probeID);
if exist(outputDir, 'dir') ~= 7
    mkdir(outputDir);
end
outputStem = fullfile(outputDir, ...
    ['bar_width_peak_firing_rate_', sessionID, '_', probeID]);
exportgraphics(figureHandle, [outputStem, '.pdf'], 'ContentType', 'vector');
exportgraphics(figureHandle, [outputStem, '.png'], 'Resolution', 300);

fprintf('Saved %s.pdf\n', outputStem);
