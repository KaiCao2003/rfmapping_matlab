function report = rerun_all_rfmapping(action, scope)
% On hhw9l84, the default run overwrites matching rotate and FM outputs.
% Use rerun_all_rfmapping("check") to preview, or pass "all" as the second
% argument to include regular for either action.
arguments
    action (1,1) string {mustBeMember(action, ["run","check"])} = "run"
    scope (1,1) string {mustBeMember(scope, ["rotate_fm","all"])} = "rotate_fm"
end
matlabRoot = '/mnt/ssd4.1/Matlab';
recordings = '/mnt/senzailab/Kai/#Recording';
prepared = '/home/kai/Documents/Replay/rfmapping-rerun-inputs-20261202';
addpath(genpath(fullfile(matlabRoot, 'buzcode-master', 'externalPackages', 'FMAToolbox')));
addpath(fullfile(matlabRoot, 'Utils'));

% Same ON/good-unit, timing and detector settings as RFmapping.m / RFmapping_fm.m.
p.onlyReadGoodUnits = true;
p.VSTimeWindow = [-.1 .4];
p.nbins = 500;
p.total_deg = 360;
p.screenWidthPix = 960;
p.screenHeightPix = 240;
p.screenDeg = 360;
p.isBackgroundMoving = false;
p.isAllocentricPixelBins = false;
p.isVerticalBar = false;
p.isFineResolution = false;
p.isUseRealCoordinate = true;
p.barBinWidthDeg = 3;
p.rotationOffsetSign = 1;
p.rotationBinCount = 30; % 120 writes separate rotation_120 maps.
p.saveinjson = false;
p.rfPythonExecutable = '/home/kai/.virtualenvs/rfmapping/bin/python';
p.rfPythonScript = '/home/kai/Developer/rfmapping/locate_rf.py';
p.rfTimeRange = [0 .2];
p.maxZeroBins = 2;
p.rfSigma2d = [4.5 -3];
p.rfSigma1d = [1 -.75];
p.rfReference2d = 'bottom_row';
p.rfSmoothing2d = true;
p.rfSurroundDecay = 0;
p.dropBins = 1;
p.dropBins2d = [2 2];
p.rfWrapX = true;
p.rfPlotWorkers = 8;
p.lum = 1;

% Mouse, date, RF stimulus sessions, free-moving subset, fixed full-height bar subset, recorded probes.
days = {
    'm14', '260609', [2 3], [], [], 'AB';
    'm14', '260615', [2 3], [], [], 'AB';
    'm15', '260624', [2 3], [], [], 'AB';
    'm15', '260625', [2 3 4], [], [], 'AB';
    'm15', '260630', [2 3 4], [], [], 'AB';
    'm15', '260701', [1 2 3 4], [], [], 'AB';
    'm15', '260714', [2 3], [], [], 'AB';
    'm15', '260716', [2 3 4], [], [], 'AB';
    'm19', '260820', [2 3 4 5], 2, 5, 'A';
    'm19', '260821', [2 3 4 5 6], 6, 5, 'A';
    'm19', '260824', [2 3 4 5], [], [], 'A';
    'm19', '260827', [1 2 3 5 7 10], 10, 3, 'A';
    'm19', '260831', 1, [], [], 'A';
    'm20', '260917', 1, [], [], 'A';
    'm20', '260918', [1 2 3 5 7 10], 10, 3, 'A';
    'm20', '260921', [1 2 3 5 7 10], 10, 3, 'A';
    'm20', '260922', [1 3], 3, [], 'A';
    'm21', '261006', [2 3 4 6 10], 10, 4, 'A';
    'm21', '261007', [1 2], [], [], 'A';
    'm22', '261008', [1 2 3 5 7 10], 10, 3, 'A';
    'm22', '261009', 1, [], [], 'A';
    'm22', '261015', 1, [], [], 'A';
    'm22', '261019', 1, [], [], 'A';
    'm23', '261015', [1 2 3 5 7 10], 10, 3, 'A';
    'm23', '261019', 1, [], [], 'A';
    'm24', '261103', [1 2 3 5 7 10], 10, 3, 'A';
    'm24', '261104', [1 2 3 5 7 9], 9, 3, 'A';
};
vars = {'Mouse','Session','Probe','Mode','Status','Detail'};
report = table('Size',[0 numel(vars)],'VariableTypes',repmat("string",1,numel(vars)),'VariableNames',vars);
if action == "run"
    viewRoot = tempname;
    mkdir(viewRoot);
    % -P unlinks the temporary symlinks without descending into the recording tree.
    cleanup = onCleanup(@() system(sprintf('find -P "%s" -depth -delete',viewRoot)));
end
for d = 1:size(days,1)
    [mouse, date, sessionNumbers, fmNumbers, fixedBarNumbers, probes] = days{d,:};
    p.fullHeightBarSessions = [fmNumbers, fixedBarNumbers];
    for n = sessionNumbers
        sessionID = sprintf('%s_%d',date,n);
        raw = fullfile(recordings,mouse,date,sessionID);
        data = fullfile(raw,'data');
        extra = fullfile(prepared,mouse,sessionID,'data');
        trialsFile = fullfile(raw,[date '.mat']);
        trials = load(trialsFile,'trials').trials;
        timeFile = fullfile(extra,'on_list_times.npy');
        useView = isfile(timeFile);
        if ~useView
            timeFile = fullfile(data,'on_list_times.npy');
        end
        edges = [];
        timeIssue = "missing on_list_times.npy";
        if isfile(timeFile)
            edges = readNPY(timeFile);
            if numel(edges) == numel(trials)+1 && all(isfinite(edges(:))) && all(diff(edges(:)) > 0)
                timeIssue = "";
            else
                timeIssue = "ADC clock must have one ordered onset per trial plus the final end";
            end
        end
        pxPerDeg = p.screenWidthPix / p.screenDeg;
        rotateIssue = checkGeometry(data,trials,edges,timeIssue,pxPerDeg,'',p.lum);
        if ismember(n,fmNumbers)
            calib = fullfile(raw,[date '.calib']);
            fmIssue = checkGeometry(data,trials,edges,timeIssue,pxPerDeg,calib,p.lum);
            modes = ["regular","rotate","fm"];
            issues = [timeIssue,rotateIssue,fmIssue];
        else
            modes = ["regular","rotate"];
            issues = [timeIssue,rotateIssue];
        end
        selectedModeIndices = find(scope == "all" | modes ~= "regular");
        % The standard two-bottom-row RF detector requires at least two stimulus heights.
        p.runRfDetection = numel(unique([trials.Square_PositionY])) >= 2;
        p.base_dir = [fullfile(recordings,mouse) '/'];
        if action == "run" && useView
            makeInputView(viewRoot,mouse,date,sessionID,raw,probes,timeFile);
            p.base_dir = [fullfile(viewRoot,mouse) '/'];
        end
        p.date = date;
        for probe = probes
            spikeIssue = checkSpikes(raw,n,probe);
            p.probelist = probe;
            for j = selectedModeIndices
                mode = modes(j);
                reasons = [spikeIssue,issues(j)];
                issue = strjoin(reasons(reasons ~= ""), "; ");
                status = "ready";
                if issue ~= ""
                    status = "blocked";
                elseif action == "run"
                    fprintf('%s %s Probe%s %s\n',mouse,sessionID,probe,mode);
                    try
                        if mode == "regular"
                            ensureDir(fullfile(data,'rfmapping'));
                            if p.runRfDetection
                                ensureDir(fullfile(data,'tc_comparison'));
                            end
                        else
                            ensureDir(fullfile(data,'rfmapping_cw'));
                        end
                        if mode == "fm"
                            p.sessionList = string(n); % FM core accepts text IDs.
                            RFmapping_core_fm(p);
                        else
                            p.sessionList = n; % Regular/rotate core accepts integer IDs.
                            p.isRotation = mode == "rotate";
                            RFmapping_core(p);
                        end
                        status = "done";
                    catch err
                        status = "failed";
                        issue = string(err.message);
                        warning('RFbatch:JobFailed','%s %s Probe%s %s: %s',mouse,sessionID,probe,mode,issue);
                    end
                end
                report(end+1,:) = {string(mouse),string(sessionID),string(probe),mode,status,issue}; %#ok<AGROW>
            end
        end
    end
end
disp(groupsummary(report,{'Mode','Status'}));
disp(report(ismember(report.Status,["blocked","failed"]),:));
end

function issue = checkGeometry(data,trials,edges,timeIssue,pxPerDeg,calib,lum)
files = string(fullfile(data,'hd_trials_times.npy'));
if ~isempty(calib)
    files = [files,fullfile(data,'position_trials_time.npy'),string(calib)];
end
[~,names,exts] = fileparts(files(~isfile(files)));
issue = strjoin([timeIssue(timeIssue ~= ""), "missing " + names + exts], "; ");
if issue ~= ""
    return
end
try
    geometry = RFmapping_npy_geometry(data,trials,edges,pxPerDeg,calib);
    if ~any(isfinite(geometry.egoCenterDeg(:)) & [trials.Square_Luminance].' == lum)
        issue = "no usable onset measurement for the selected luminance";
    end
catch err
    issue = string(err.message);
end
end

function issue = checkSpikes(raw,n,probe)
ks = fullfile(raw,'kilosort',['Probe' probe],sprintf('kilosort_%d',n));
files = [string(fullfile(ks,'spike_clusters.npy')),string(fullfile(ks,'cluster_KSLabel.tsv')), ...
    string(fullfile(raw,'data',['probe' probe],'adc_spike_time.npy'))];
missing = files(~isfile(files));
issue = "";
if ~isempty(missing)
    [~,name,ext] = fileparts(missing);
    issue = "missing " + strjoin(name+ext,", ");
end
end

function makeInputView(root,mouse,date,id,raw,probes,timeFile)
% The cores read below a single base_dir. Use the prepared ADC boundaries
% together with the recording's original VS, spike, HD and position files.
target = fullfile(root,mouse,date,id);
dest = fullfile(target,'data');
mkdir(dest);
linkFile(fullfile(raw,[date '.mat']),fullfile(target,[date '.mat']));
calib = [date '.calib'];
if isfile(fullfile(raw,calib))
    linkFile(fullfile(raw,calib),fullfile(target,calib));
end
linkFile(fullfile(raw,'kilosort'),fullfile(target,'kilosort'));
for probe = probes
    item = ['probe' probe];
    linkFile(fullfile(raw,'data',item),fullfile(dest,item));
end
linkFile(timeFile,fullfile(dest,'on_list_times.npy'));
for name = ["hd_trials_times.npy","position_trials_time.npy"]
    source = fullfile(raw,'data',name);
    if isfile(source)
        linkFile(source,fullfile(dest,name));
    end
end
for item = ["rfmapping","rfmapping_cw","tc_comparison"]
    linkFile(fullfile(raw,'data',item),fullfile(dest,item));
end
end

function linkFile(source,target)
result = system(sprintf('ln -s -- "%s" "%s"',source,target));
assert(result == 0,'Could not link %s to %s',target,source);
end

function ensureDir(path)
if ~isfolder(path)
    [ok,msg] = mkdir(path);
    assert(ok,'%s',msg);
end
end
