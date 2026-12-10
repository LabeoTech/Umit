function outData = calculateResponseFeatures(data, varargin)
%CALCULATERESPONSEFEATURES Extract response features from ROI event data.
%
%   outData = calculateResponseFeatures(data)
%   outData = calculateResponseFeatures(data, 'STD_threshold', 1.5, ...)
%
%   This function calculates response features from ROI-organized temporal
%   data split by event. It is intended to operate on the roi UMT output of
%   getDataFromROI when the selected entry uses dimensions {'ROI','T','E'}.
%
%   Inputs:
%       data - Name or path of a .umt file holding one ROI UMT struct (kind
%              'roi', one entry with dimensions {'ROI','T','E'}). UMT structs
%              in RAM, arrays, and other files are not supported.
%
%   Name-Value parameters:
%       STD_threshold    - Positive scalar multiplier used to define the
%                          response threshold from the baseline standard
%                          deviation. Default: 1
%       ResponsePolarity - 'positive' or 'negative'. Default: 'positive'
%       TimeWindow_sec   - 'all' or [start end] in seconds relative to
%                          stimulus onset, where 0 is the first frame after
%                          the baseline period. Default: 'all'
%                          In the PipelineManager parameter editor, type
%                          'all' or the two numbers separated by spaces,
%                          commas or semicolons, optionally in brackets
%                          (e.g. [1.2, 2.2], 1.2 2.2, 1.2;2.2).
%
%   Output:
%       outData - ROI UMT structure with one entry using dimensions
%                 {'ROI','Measure','E'} (saved as .umt by PipelineManager).
%
%   Required workflow:
%       split_data_by_event -> getDataFromROI -> calculateResponseFeatures
%
%       split_data_by_event is the usual producer of an event-split image
%       UMT. It supplies top-level eventInfo with eventAxisMode set to
%       'instances' and baselinePeriod from EventsManager. Any other
%       producer that supplies an equivalent valid event-split image UMT
%       can be used instead.
%
%       getDataFromROI converts the image data to kind = 'roi', preserves
%       eventInfo and entry.meta.FrameRateHz, and must produce entry
%       dimensions {'ROI','T','E'}. Use SpatialAggFcn other than 'none';
%       entries retaining the Pixel dimension are rejected. Although
%       getDataFromROI also accepts continuous data, it cannot manufacture
%       event metadata that is absent from its input.
%
%       calculateResponseFeatures uses baselinePeriod and FrameRateHz to
%       convert the baseline and response windows from seconds to frames.
%       It cannot derive these fields or accept them as direct parameters.
%
%   Notes:
%       - The input file is loaded fully into RAM; a ROI x T x E table is
%         small next to the image data it was reduced from.
%       - The input must have kind = 'roi'.
%       - The selected entry must use dimensions {'ROI','T','E'}.
%       - Shared top-level eventInfo must exist and use
%         eventAxisMode = 'instances' or 'aggregated_repetitions'.
%       - Aggregated events (eventAxisMode = 'aggregated_repetitions', e.g.
%         after apply_aggregate_function): each E slice is a repetition
%         average, so no baseline standard deviation across repetitions
%         exists. The output then holds only PeakAmplitude, PeakLatency,
%         TimeWindowAverageAmplitude and AUCamplitude; OnsetAmplitude and
%         OnsetLatency are omitted, STD_threshold is ignored, and PeakLatency
%         is reported for every ROI (not gated by a response threshold).
%         Warnings aggregatedNoOnset, aggregatedPeakLatencyNotGated and
%         (if STD_threshold was given) STDThresholdIgnored explain this.
%       - Each E slice is one event instance and is analyzed independently.
%         Repetitions are not averaged inside this function; condition-level
%         aggregation belongs in a subsequent statistics/grouping step.
%       - baselinePeriod must exist in top-level eventInfo.
%       - Latencies are measured from the first response frame, so a
%         response peaking on that frame reports a latency of 0 s.
%       - AUCamplitude integrates the baseline-corrected response over the
%         selected window with unit frame spacing, omitting NaN samples.
%       - If the first event instance came sooner than the baseline period
%         after the recording start, split_data_by_event filled the baseline
%         frames that trial lacks with the mean of the ones it has. How many
%         follows from eventInfo.onsetSec (ON time of the first instance),
%         baselinePeriod and FrameRateHz; for files without onsetSec they are
%         recognised by a leading run of identical values (at least 2
%         frames, not the whole baseline) in the first E slice. The baseline
%         standard deviation of that trial is then replaced, per ROI, by the
%         mean of the baseline standard deviations of the other selected
%         trials of its condition (at least 2 trials are needed), and
%         warning Umitoolbox:calculateResponseFeatures:firstTrialBaselineFilled
%         is raised. Without another trial, the std is kept and the warning
%         says the first instance's onset threshold may be too low.
%       - The baseline level is the median (not mean) of the baseline
%         period, matching the convention used elsewhere in Analysis/
%         (normalizeBSLN, apply_detrend, genAmplitudeMaps).
%       - FrameRateHz must exist in the selected entry meta.
%       - ROI entries that retain the Pixel dimension are not supported by
%         this function in the current version.
%       - PeakAmplitude and AUCamplitude are reported for every ROI, even
%         when its peak does not cross the STD_threshold response
%         threshold. OnsetLatency and PeakLatency are only defined for
%         ROIs that do cross threshold and stay NaN otherwise.
%       - With ResponsePolarity='negative', the trace is sign-flipped
%         before all feature computation, so PeakAmplitude/OnsetAmplitude
%         report a positive magnitude of the negative-going response, not
%         a negative value relative to the original data.


default_Output = 'RespFeatures.umt';

if nargin == 1 && (ischar(data) || (isstring(data) && isscalar(data))) ...
        && strcmpi(strtrim(char(string(data))), 'pipelineInfo')
    outData = localPipelineInfo();
    return
end

p = inputParser;
p.FunctionName = mfilename;

addRequired(p, 'data');
addParameter(p, 'STD_threshold', 1, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
addParameter(p, 'ResponsePolarity', 'positive', @(x) (ischar(x) || (isstring(x) && isscalar(x))) && ...
    ismember(lower(char(string(x))), {'positive','negative'}));
addParameter(p, 'TimeWindow_sec', 'all', @(x) iValidateTimeWindowInput(x));

parse(p, data, varargin{:});

STD_threshold = double(p.Results.STD_threshold);
responsePolarity = char(string(p.Results.ResponsePolarity));
timeWindowSec = p.Results.TimeWindow_sec;

assert(ischar(data) || (isstring(data) && isscalar(data)), ...
    'Umitoolbox:calculateResponseFeatures:InvalidInputType', ...
    'Input data must be the name or path of a .umt file (UMT structs and arrays are not supported).');

dataFile = char(string(data));
assert(isfile(dataFile), ...
    'Umitoolbox:calculateResponseFeatures:InputFileNotFound', ...
    'Input file "%s" was not found.', dataFile);
[~, ~, ext] = fileparts(dataFile);
assert(strcmpi(ext, '.umt'), ...
    'Umitoolbox:calculateResponseFeatures:UnsupportedInputFile', ...
    'Unsupported input file extension "%s". Only .umt files are supported.', ext);

data = loadData(dataFile);
assert(isstruct(data) && isscalar(data), ...
    'Umitoolbox:calculateResponseFeatures:InvalidUMTFile', ...
    'The file "%s" does not hold a scalar roi UMT struct.', dataFile);

validateUMTStruct(data, 'requireEventInfo', true);

assert(strcmpi(char(string(data.kind)), 'roi'), ...
    'Umitoolbox:calculateResponseFeatures:InvalidUMTKind', ...
    'Input UMT must have kind = "roi".');

assert(isfield(data, 'eventInfo') && isstruct(data.eventInfo), ...
    'Umitoolbox:calculateResponseFeatures:MissingEventInfo', ...
    'Input roi UMT must contain shared top-level eventInfo.');

eventAxisMode = lower(char(string(data.eventInfo.eventAxisMode)));
assert(ismember(eventAxisMode, {'instances','aggregated_repetitions'}), ...
    'Umitoolbox:calculateResponseFeatures:InvalidEventAxisMode', ...
    'Input eventInfo.eventAxisMode must be "instances" or "aggregated_repetitions".');
isAggregated = strcmp(eventAxisMode, 'aggregated_repetitions');

assert(isfield(data.eventInfo, 'baselinePeriod') && ~isempty(data.eventInfo.baselinePeriod), ...
    'Umitoolbox:calculateResponseFeatures:MissingBaselinePeriod', ...
    'Input eventInfo must contain baselinePeriod.');

entryNames = fieldnames(data.data);
assert(~isempty(entryNames), ...
    'Umitoolbox:calculateResponseFeatures:EmptyInput', ...
    'Input roi UMT contains no data entries.');
assert(isscalar(entryNames), ...
    'Umitoolbox:calculateResponseFeatures:multipleCompatibleUMTEntries', ...
    ['Multiple compatible data entries were found in the UMT input. ' ...
     'The current version can process only one entry.']);

entryName = entryNames{1};
entry = data.data.(entryName);
dimNames = cellstr(string(entry.dimNames));

assert(~any(strcmp(dimNames, 'Pixel')), ...
    'Umitoolbox:calculateResponseFeatures:PixelDimensionNotSupported', ...
    ['Inputs that retain the Pixel dimension are not supported in the ' ...
     'current version. Aggregate ROI pixels first in getDataFromROI.']);

assert(isequal(dimNames, {'ROI','T','E'}), ...
    'Umitoolbox:calculateResponseFeatures:InvalidInputDims', ...
    'Input ROI entry must use dimensions {''ROI'',''T'',''E''}.');

assert(isfield(entry, 'meta') && isstruct(entry.meta) && isfield(entry.meta, 'FrameRateHz') && ...
    ~isempty(entry.meta.FrameRateHz), ...
    'Umitoolbox:calculateResponseFeatures:MissingFrameRate', ...
    'Input ROI entry meta must contain FrameRateHz.');

frameRateHz = double(entry.meta.FrameRateHz);
baselinePeriodSec = double(data.eventInfo.baselinePeriod);
roiData = single(entry.value);

nROI = size(roiData, 1);
nT = size(roiData, 2);
nE = size(roiData, 3);

baselineFrames = round(baselinePeriodSec * frameRateHz);
baselineFrames = max(1, min(baselineFrames, nT));
assert(baselineFrames < nT, ...
    'Umitoolbox:calculateResponseFeatures:InvalidTimeWindow', ...
    ['The baseline period consumes the entire recording. At least one ' ...
     'response frame is required.']);

if ischar(timeWindowSec) || (isstring(timeWindowSec) && isscalar(timeWindowSec))
    frOn = baselineFrames + 1;
    frOff = nT;
else
    timeWindowSec = double(timeWindowSec(:).');
    % Frame baselineFrames+1 is the first response frame, i.e. t = 0 after
    % stimulus onset. Anchoring on baselineFrames instead would reject the
    % natural "0 to N seconds" request that this parameter advertises.
    frOn = baselineFrames + 1 + round(timeWindowSec(1) * frameRateHz);
    frOff = baselineFrames + 1 + round(timeWindowSec(2) * frameRateHz);

    assert(frOn >= baselineFrames + 1 && frOff <= nT && frOn <= frOff, ...
        'Umitoolbox:calculateResponseFeatures:InvalidTimeWindow', ...
        ['TimeWindow_sec is out of range for the available response ' ...
         'duration.']);
end

if isAggregated
    % Each E slice is already an average over repetitions. Averaging shrinks
    % the noise, so the baseline std of an averaged trace is not comparable
    % to a single-trial threshold: the threshold-based features are skipped.
    featureNames = { ...
        'PeakAmplitude', ...
        'PeakLatency', ...
        'TimeWindowAverageAmplitude', ...
        'AUCamplitude'};

    warning('Umitoolbox:calculateResponseFeatures:aggregatedNoOnset', ...
        ['Input events are aggregated (eventAxisMode = "aggregated_repetitions"). ' ...
         'The baseline standard deviation across repetitions is not available, ' ...
         'so the STD-threshold features OnsetAmplitude and OnsetLatency cannot ' ...
         'be computed and are omitted from the output. Only PeakAmplitude, ' ...
         'PeakLatency, TimeWindowAverageAmplitude and AUCamplitude are reported.']);
    warning('Umitoolbox:calculateResponseFeatures:aggregatedPeakLatencyNotGated', ...
        ['Without the STD threshold, PeakLatency is not gated by a response ' ...
         'criterion: it is reported for every ROI, even when the trace shows ' ...
         'no real response (it is then the position of the largest noise ' ...
         'value in the time window).']);
    if ~ismember('STD_threshold', p.UsingDefaults)
        warning('Umitoolbox:calculateResponseFeatures:STDThresholdIgnored', ...
            ['STD_threshold was specified but is ignored: aggregated events ' ...
             'have no baseline standard deviation across repetitions.']);
    end
else
    featureNames = { ...
        'PeakAmplitude', ...
        'PeakLatency', ...
        'TimeWindowAverageAmplitude', ...
        'AUCamplitude', ...
        'OnsetAmplitude', ...
        'OnsetLatency'};
end

nMeasure = numel(featureNames);
outVals = nan(nROI, nMeasure, nE, 'single');

if ~isAggregated
    % Baseline standard deviation of every trial (the onset threshold's spread).
    stdBsln = reshape(std(roiData(:, 1:baselineFrames, :), 0, 2, 'omitnan'), nROI, nE);
    stdBsln = iCorrectFilledFirstTrialStd(stdBsln, roiData(:, 1:baselineFrames, 1), ...
        data.eventInfo, round(baselinePeriodSec * frameRateHz), frameRateHz);
end

for iEvent = 1:nE
    avgResp = roiData(:, :, iEvent);

    if strcmpi(responsePolarity, 'negative')
        avgResp = -1 .* avgResp;
    end

    avgBsln = median(avgResp(:, 1:baselineFrames), 2, 'omitnan');

    windowResp = avgResp(:, frOn:frOff);
    [peakValue, peakIdxLocal] = max(windowResp, [], 2);
    peakIdx = frOn + peakIdxLocal - 1;

    avgAmp = mean(windowResp, 2, 'omitnan') - avgBsln;
    % Integrate the baseline-corrected trace over the response window.
    % Subtracting a separate baseline integral would compare areas over two
    % different supports, so the correction would scale with the ratio of
    % the two window lengths.
    aucAmp = iTrapzOmitNaN(windowResp - avgBsln);
    peakAmp = peakValue - avgBsln;

    if isAggregated
        % No threshold: latency of the window maximum for every ROI.
        peakLat = single((peakIdx - baselineFrames - 1) / frameRateHz);
        outVals(:, 1, iEvent) = peakAmp;
        outVals(:, 2, iEvent) = peakLat;
        outVals(:, 3, iEvent) = avgAmp;
        outVals(:, 4, iEvent) = aucAmp;
        continue
    end

    thr = avgBsln + STD_threshold .* stdBsln(:, iEvent);
    onsetAmp = nan(nROI, 1, 'single');
    onsetLat = nan(nROI, 1, 'single');
    peakLat = nan(nROI, 1, 'single');

    for iROI = 1:nROI
        if peakValue(iROI) > thr(iROI)
            onsetLocal = find(avgResp(iROI, frOn:frOff) > thr(iROI), 1, 'first');
            if ~isempty(onsetLocal)
                onsetIdx = frOn + onsetLocal - 1;
                onsetAmp(iROI) = avgResp(iROI, onsetIdx) - avgBsln(iROI);
                % Frame baselineFrames+1 is t = 0 after stimulus onset.
                onsetLat(iROI) = (onsetIdx - baselineFrames - 1) / frameRateHz;
                peakLat(iROI) = (peakIdx(iROI) - baselineFrames - 1) / frameRateHz;
            end
        end
    end

    outVals(:, 1, iEvent) = peakAmp;
    outVals(:, 2, iEvent) = peakLat;
    outVals(:, 3, iEvent) = avgAmp;
    outVals(:, 4, iEvent) = aucAmp;
    outVals(:, 5, iEvent) = onsetAmp;
    outVals(:, 6, iEvent) = onsetLat;
end

labels = struct();
if isfield(data, 'labels') && isfield(data.labels, 'ROI')
    labels.ROI = data.labels.ROI;
else
    labels.ROI = arrayfun(@num2str, 1:nROI, 'UniformOutput', false);
end
labels.Measure = featureNames;

outData = genUMTStruct( ...
    outVals, ...
    'kind', 'roi', ...
    'entryName', entryName, ...
    'dimNames', {'ROI','Measure','E'}, ...
    'labels', labels, ...
    'eventInfo', data.eventInfo);

% =========================================================================
% Local pipeline info
% =========================================================================
    function info = localPipelineInfo()
        info = PipelineManager.createPipelineInfo(mfilename, ...
            'Calculate ROI response features from roi UMT event data.');
info = PipelineManager.setDocPage(info, 'documentation/userDocs/fcns/calculateResponseFeatures.html');

        info.version = '2.0.0';

        info = PipelineManager.addInput( ...
            info, ...
            'data', ...
            'ProcessedData', ...
            '.umt file holding a ROI UMT with dimensions {ROI,T,E}.', ...
            'kind', 'input', ...
            'position', 1, ...
            'callType', 'positional', ...
            'isData', true, ...
            'supportsFile', true, ...
            'dataMode', 'file');

        info = PipelineManager.addInput( ...
            info, ...
            'STD_threshold', ...
            'parameter', ...
            'Baseline standard-deviation multiplier used for thresholding.', ...
            'kind', 'parameter', ...
            'default', 1, ...
            'allowed', [0 Inf], ...
            'callType', 'namevalue');

        info = PipelineManager.addInput( ...
            info, ...
            'ResponsePolarity', ...
            'parameter', ...
            'Response polarity: positive or negative.', ...
            'kind', 'parameter', ...
            'default', 'positive', ...
            'allowed', {'positive','negative'}, ...
            'callType', 'namevalue');

        info = PipelineManager.addInput( ...
            info, ...
            'TimeWindow_sec', ...
            'parameter', ...
            'Response time window in seconds or ''all''.', ...
            'kind', 'parameter', ...
            'default', 'all', ...
            'allowed', {'all',[0 Inf]}, ...
            'callType', 'namevalue');

        info = PipelineManager.addOutput( ...
            info, ...
            'outData', ...
            'ProcessedData', ...
            'data', ...
            'ROI feature UMT output.', ...
            default_Output, ...
            1, ...
            'isData', true);
    end
end

function tf = iValidateTimeWindowInput(x)
%IVALIDATETIMEWINDOWINPUT Validate TimeWindow_sec input.

tf = false;

if ischar(x) || (isstring(x) && isscalar(x))
    tf = strcmpi(char(string(x)), 'all');
    return
end

if isnumeric(x) && isvector(x) && numel(x) == 2
    x = double(x(:).');
    tf = all(isfinite(x)) && all(x >= 0) && x(1) <= x(2);
end
end

function stdBsln = iCorrectFilledFirstTrialStd(stdBsln, firstBaseline, eventInfo, evOnsetFrame, frameRateHz)
%ICORRECTFILLEDFIRSTTRIALSTD Replace the baseline std of a filled first trial.
%
%   split_data_by_event fills the baseline frames the first trial lacks (the
%   first event came sooner than the baseline period after the recording
%   start) with the mean of the baseline frames it has. Those frames carry
%   no noise, so the std of that baseline is too small and the onset
%   threshold too low.
%
%   How many frames were filled follows from the event timing, as in
%   EventsManager.getFrameMatrix: evOnsetFrame - ceil(onsetSec(1)*rate), when
%   positive, with eventInfo.onsetSec the ON time of the first instance
%   (s from the recording start). Files written before eventInfo.onsetSec
%   existed lack it: then the filled frames are recognised by a leading run
%   of identical values in every ROI (at least 2 frames, not the whole
%   baseline).
%
%   The std of the first trial is then taken from the other trials of its
%   condition (ignored instances excluded): the mean of their baseline
%   stds, per ROI. A condition with no other trial cannot be corrected: a
%   warning says so and the std is kept.
%
%   STDBSLN is ROI-by-E; FIRSTBASELINE is the ROI-by-baselineFrames data of
%   the first E slice.

if isfield(eventInfo, 'onsetSec') && numel(eventInfo.onsetSec) == size(stdBsln, 2) && ...
        ~isnan(eventInfo.onsetSec(1))
    nFilled = max(0, evOnsetFrame - ceil(double(eventInfo.onsetSec(1)) * frameRateHz));
    if nFilled < 1 || nFilled >= size(firstBaseline, 2)
        return
    end
else
    nFilled = 1;
    while nFilled < size(firstBaseline, 2) && ...
            all(firstBaseline(:, nFilled + 1) == firstBaseline(:, 1))
        nFilled = nFilled + 1;
    end
    if nFilled < 2 || nFilled >= size(firstBaseline, 2)
        % No filled run, or the whole baseline is constant (a filled trial
        % always keeps at least one real baseline frame): nothing to correct.
        return
    end
end

nE = size(stdBsln, 2);
eventID = eventInfo.eventID(:);
selected = true(nE, 1);
if isfield(eventInfo, 'selected') && numel(eventInfo.selected) == nE
    selected = logical(eventInfo.selected(:));
end
pool = [];
if numel(eventID) == nE
    pool = find(eventID == eventID(1) & selected);
    pool(pool == 1) = [];
end

if isempty(pool)
    warning('Umitoolbox:calculateResponseFeatures:firstTrialBaselineFilled', ...
        ['The first %d baseline frames of the first event instance were filled by ' ...
         'split_data_by_event (the event came sooner than the baseline period after ' ...
         'the recording start). Its baseline ' ...
         'standard deviation is too small, but its condition has no other selected trial ' ...
         'to take it from (at least 2 are needed), so it was kept: the onset ' ...
         'threshold, OnsetLatency and PeakLatency of the first instance may be too early.'], nFilled);
    return
end

stdBsln(:, 1) = mean(stdBsln(:, pool), 2, 'omitnan');
warning('Umitoolbox:calculateResponseFeatures:firstTrialBaselineFilled', ...
    ['The first %d baseline frames of the first event instance were filled by ' ...
     'split_data_by_event (the event came sooner than the baseline period after ' ...
     'the recording start). Its baseline ' ...
     'standard deviation was replaced by the mean of the %d other selected trial(s) of ' ...
     'its condition.'], nFilled, numel(pool));
end

function area = iTrapzOmitNaN(values)
%ITRAPZOMITNAN Trapezoidal integration along dim 2 that omits NaN samples.
%
%   With unit spacing, TRAPZ is the weighted sum of the samples using
%   weights [0.5 1 ... 1 0.5]. Applying those weights with 'omitnan' matches
%   TRAPZ exactly on finite data while keeping the NaN convention used by
%   every other reduction in this function.

nSamples = size(values, 2);

if nSamples < 2
    area = zeros(size(values,1), 1, 'like', values);
    return
end

weights = ones(1, nSamples, 'like', values);
weights(1) = 0.5;
weights(end) = 0.5;

area = sum(values .* weights, 2, 'omitnan');
end
