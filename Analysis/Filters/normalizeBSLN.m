function outData = normalizeBSLN(data, SaveFolder, varargin)
%NORMALIZEBSLN Normalize image data by baseline (DeltaR/R0).
%
%   outData = normalizeBSLN(data, SaveFolder)
%   outData = normalizeBSLN(data, SaveFolder, ...
%       'normalizationMode', mode, ...
%       'baselineMode', baselineMode, ...
%       'b_centerAtOne', tf)
%
% Inputs:
%   data       : .dat filename (or path) with axes Y-X-T (continuous) or
%                Y-X-T-E (event-split, e.g. split_data_by_event output), or
%                a single-precision array of the same layout (3-D = Y-X-T,
%                4-D = Y-X-T-E). UMT structs and .umt files are not
%                supported.
%
%   SaveFolder : Folder of the .dat output; for trial mode it also holds
%                events.mat. Array input writes nothing to it.
%
% Name-Value parameters:
%   normalizationMode : 'recording' or 'trial'
%                       Default: 'recording'
%                         - 'recording': Y-X-T only. The baseline is taken
%                           from the start of the recording.
%                         - 'trial': Y-X-T-E only. The baseline of every
%                           trial is the baseline period of events.mat.
%                       On a Y-X-T-E file 'recording' does not apply: it is
%                       replaced by 'trial' with the warning
%                       normalizeBSLN:RecordingModeOnEventSplit, and a
%                       numeric baselineMode is ignored.
%
%   baselineMode      : 'auto' or positive numeric scalar (seconds)
%                       Default: 'auto'
%                       Notes:
%                         - recording mode (Y-X-T):
%                             * 'auto'  => first 20%% of T
%                             * numeric => first baselineMode seconds
%                         - trial mode:
%                             * must be 'auto'
%                             * baseline uses the baseline period of
%                               events.mat
%
%   b_centerAtOne     : Logical scalar. If true, add 1 after DeltaR/R0.
%                       Default: false
%
%   FrameRateHz       : Frame rate of DATA (Hz), needed for a numeric
%                       baselineMode and for trial mode. PipelineManager
%                       injects it from the data flowing into the step; the
%                       .dat header provides it otherwise (an array has no
%                       header, so a direct caller must pass it).
%                       AcqInfos.mat is not used (resolveDataInfoValue).
%
%   DimNames          : Axis layout of DATA, e.g. {'Y','X','T','E'}.
%                       PipelineManager injects it from the data flowing into
%                       the step. Only an array needs it, and only to mark a
%                       3-D array as a single-trial Y-X-T-E split (see Notes);
%                       a .dat file carries its layout in the header.
%
% Output:
%   outData           : .dat input: full path of the .dat output
%                       ("normBSLN.dat" in SaveFolder), with the same axes
%                       and sizes as the input (single precision). A Y-X-T-E
%                       file keeps its E axis: every trial is normalized on
%                       its own, ignored instances included, so the E axis
%                       still matches events.mat.
%                       Array input: the normalized single array, same size.
%
% Notes:
%   - The baseline of each pixel (and trial) is the median over the baseline
%     frames, omitting NaN; a zero baseline is replaced by 1. Both input
%     modes share the same computation.
%   - The input must be raw intensities: the result is divided by the
%     baseline. Zero-centered data (already normalized by normalizeBSLN
%     without b_centerAtOne, z-scored, or baseline-subtracted) have a baseline
%     near 0. When at least 20 %% of the pixels (and trials) have a baseline
%     smaller than 3 times the spread of their baseline frames, the function
%     warns once (Umitoolbox:normalizeBSLN:ZeroCenteredInput); the result is
%     not changed. The check needs at least 3 baseline frames.
%   - A .dat file is streamed in X slabs sized from the available RAM and
%     the output is written slab by slab (Low-RAM mode is always on).
%   - An array is normalized in RAM. Peak memory: the input, the normalized
%     copy, and a baseline-sized temporary.
%   - A Y-X-T-E array with a single trial (E = 1) loses its trailing
%     singleton axis in MATLAB and arrives as Y-X-T. In trial mode such an
%     array is taken as that one trial when DimNames says {'Y','X','T','E'}
%     (PipelineManager injects it from the data; a direct caller passes it).
%     With DimNames {'Y','X','T'} (continuous) or no DimNames it is rejected
%     (normalizeBSLN:TrialModeRequiresEventSplit). The output keeps the
%     input's Y-X-T size.
%   - Continuous data are not split here: trial mode needs an event-split
%     file, so split it first with split_data_by_event.

default_Output = 'normBSLN.dat';

if nargin == 1 && (ischar(data) || (isstring(data) && isscalar(data))) ...
        && strcmpi(strtrim(char(string(data))), 'pipelineInfo')
    outData = localPipelineInfo();
    return
end

p = inputParser;
p.FunctionName = mfilename;

addRequired(p, 'data');
addRequired(p, 'SaveFolder', @(x) ischar(x) || (isstring(x) && isscalar(x)));

addParameter(p, 'normalizationMode', 'recording', ...
    @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'baselineMode', 'auto', ...
    @(x) (((ischar(x) || (isstring(x) && isscalar(x))) && strcmpi(char(string(x)), 'auto')) || ...
         (isnumeric(x) && isscalar(x) && isfinite(x) && x > 0)));
addParameter(p, 'b_centerAtOne', false, ...
    @(x) islogical(x) && isscalar(x));
addParameter(p, 'FrameRateHz', []);
addParameter(p, 'DimNames', []);

parse(p, data, SaveFolder, varargin{:});

SaveFolder = char(string(p.Results.SaveFolder));
normalizationMode = lower(char(string(p.Results.normalizationMode)));
baselineMode = p.Results.baselineMode;
b_centerAtOne = p.Results.b_centerAtOne;
explicitRate = p.Results.FrameRateHz;
explicitDimNames = p.Results.DimNames;
if ~isempty(explicitDimNames)
    spec = sourceInfoFields();
    if ~spec(strcmp({spec.field}, 'dimNames')).isValid(explicitDimNames)
        error('normalizeBSLN:InvalidDimNames', ...
            'DimNames must be a valid .dat axis layout, e.g. {''Y'',''X'',''T'',''E''}.');
    end
    explicitDimNames = cellstr(string(explicitDimNames(:).'));
end

if ~ismember(normalizationMode, {'recording','trial'})
    error('normalizeBSLN:InvalidNormalizationMode', ...
        'normalizationMode must be ''recording'' or ''trial''.');
end

if strcmpi(normalizationMode, 'trial')
    if ~(ischar(baselineMode) || (isstring(baselineMode) && isscalar(baselineMode))) || ...
            ~strcmpi(char(string(baselineMode)), 'auto')
        error('normalizeBSLN:InvalidBaselineModeForTrial', ...
            'baselineMode must be ''auto'' when normalizationMode = ''trial''.');
    end
end

if ~isfolder(SaveFolder)
    error('normalizeBSLN:InvalidSaveFolder', ...
        'SaveFolder "%s" does not exist.', SaveFolder);
end

if isnumeric(data)
    outData = iNormalizeArray(data, SaveFolder, normalizationMode, baselineMode, ...
        b_centerAtOne, explicitRate, explicitDimNames);
    return
end

if ~(ischar(data) || (isstring(data) && isscalar(data)))
    error('normalizeBSLN:UnsupportedInputType', ...
        ['Input "data" must be the name or path of a .dat file or a single-precision ' ...
         'Y-X-T / Y-X-T-E array (UMT structs and .umt files are not supported).']);
end

dataFile = char(string(data));
if ~isfile(dataFile)
    altPath = fullfile(SaveFolder, dataFile);
    if isfile(altPath)
        dataFile = altPath;
    else
        error('normalizeBSLN:InputFileNotFound', ...
            'Input file "%s" was not found.', char(string(data)));
    end
end

[~, ~, ext] = fileparts(dataFile);
if ~strcmpi(ext, '.dat')
    error('normalizeBSLN:UnsupportedInputFile', ...
        'Unsupported input file extension "%s". Only .dat files are supported.', ext);
end

outData = iNormalizeDatFile(dataFile, SaveFolder, default_Output, normalizationMode, ...
    baselineMode, b_centerAtOne, explicitRate);

    function info = localPipelineInfo()
        % ramFactor 2.0: peak RAM in RAM mode was 2.01x the input file, linear from
        % 0.25 to 21.5 GiB (RAM benchmark 2026-12-13), within 1% of 2.0.
        info = PipelineManager.createPipelineInfo(mfilename, ...
            ['Normalize image data by baseline (DeltaR/R0): Y-X-T and event-split ' ...
             'Y-X-T-E data in (.dat file or in-memory array), the same kind of ' ...
             'output with the same axes out.'], ...
            'ramFactor', 2.0);
info = PipelineManager.setDocPage(info, 'documentation/userDocs/fcns/normalizeBSLN.html');
        info.version = '2.0.0';

        info = PipelineManager.addInput( ...
            info, ...
            'data', ...
            'ImageTimeSeries', ...
            ['Input .dat file or single-precision array with axes Y-X-T or ' ...
             'Y-X-T-E.'], ...
            'kind', 'input', ...
            'position', 1, ...
            'callType', 'positional', ...
            'isData', true, ...
            'supportsFile', true, ...
            'dataMode', 'either');

        info = PipelineManager.addInput( ...
            info, ...
            'SaveFolder', ...
            'SaveFolder', ...
            'Folder receiving the .dat output and, for trial mode, containing events.mat.', ...
            'kind', 'input', ...
            'position', 2, ...
            'callType', 'positional', ...
            'isData', false);

        info = PipelineManager.addInput( ...
            info, ...
            'normalizationMode', ...
            'parameter', ...
            'Normalization mode: recording or trial (event-split data only).', ...
            'kind', 'parameter', ...
            'default', 'recording', ...
            'allowed', {'recording','trial'}, ...
            'callType', 'namevalue');

        info = PipelineManager.addInput( ...
            info, ...
            'baselineMode', ...
            'parameter', ...
            'Baseline period mode: auto or numeric seconds.', ...
            'kind', 'parameter', ...
            'default', 'auto', ...
            'allowed', {'auto', [0 Inf]}, ...
            'callType', 'namevalue');

        info = PipelineManager.addInput( ...
            info, ...
            'b_centerAtOne', ...
            'parameter', ...
            'If true, center normalized data at one.', ...
            'kind', 'parameter', ...
            'default', false, ...
            'allowed', [true false], ...
            'callType', 'namevalue');

        info = PipelineManager.addInput( ...
            info, ...
            'FrameRateHz', ...
            'sourceInfo', ...
            'Frame rate of the input data (Hz), injected from the data.', ...
            'kind', 'sourceInfo', ...
            'sourceField', 'frameRateHz', ...
            'required', false);

        info = PipelineManager.addInput( ...
            info, ...
            'DimNames', ...
            'sourceInfo', ...
            ['Axis layout of the input data, injected from the data; tells a ' ...
             'single-trial event-split array (Y-X-T-E, E = 1) from continuous Y-X-T.'], ...
            'kind', 'sourceInfo', ...
            'sourceField', 'dimNames', ...
            'required', false);

        % Optional: the .dat layouts this input accepts (see assertDatLayout), so that preflight
        % can report a step whose input will have other axes before the run.
        info = PipelineManager.addAcceptedLayouts(info, 'data', {'YXT', 'YXTE'});

        info = PipelineManager.addOutput( ...
            info, ...
            'outData', ...
            'ImageTimeSeries', ...
            'data', ...
            ['Baseline-normalized output with the same axes as the input ' ...
             '(.dat file for file input, array for array input).'], ...
            default_Output, ...
            1, ...
            'isData', true);
    end
end

% =========================================================================
% Helper: streamed normalization of a Y-X-T or Y-X-T-E .dat file
% =========================================================================
function outFile = iNormalizeDatFile(inFile, SaveFolder, defaultOutput, normalizationMode, baselineMode, b_centerAtOne, explicitRate)
%INORMALIZEDATFILE Read in X slabs, normalize along T per trial, write a .dat.

Info = loadMetaData(inFile);
assertDatLayout(Info, {{'Y','X','T'}, {'Y','X','T','E'}}, 'normalizeBSLN');
Ny = datAxisSize(Info, 'Y');
Nx = datAxisSize(Info, 'X');
Nt = datAxisSize(Info, 'T');
Ne = max(1, datAxisSize(Info, 'E'));
hasE = datAxisSize(Info, 'E') > 0;

% Event-split data have no recording to normalize against: the baseline is the
% baseline period of events.mat, so recording mode is replaced by trial mode.
if hasE && strcmp(normalizationMode, 'recording')
    ignoredNote = '';
    if ~(ischar(baselineMode) || (isstring(baselineMode) && isscalar(baselineMode)))
        ignoredNote = ' The numeric baselineMode is ignored.';
    end
    warning('normalizeBSLN:RecordingModeOnEventSplit', ...
        ['"%s" is event-split (Y-X-T-E): normalizationMode "recording" does not ' ...
         'apply, using "trial" (baseline period of events.mat).%s'], inFile, ignoredNote);
    normalizationMode = 'trial';
    baselineMode = 'auto';
end

isTrialMode = strcmp(normalizationMode, 'trial');
if isTrialMode && ~hasE
    error('normalizeBSLN:TrialModeRequiresEventSplit', ...
        ['Trial-mode normalization needs an event-split Y-X-T-E file ("%s" has ' ...
         'axes %s). Split it first with split_data_by_event.'], inFile, ...
        strjoin(cellstr(string(Info.dimNames(:).')), '-'));
end

% The frame rate matters only for a numeric baseline or for trial mode.
needsRate = isTrialMode || ~(ischar(baselineMode) || (isstring(baselineMode) && isscalar(baselineMode)));
freqHz = NaN;
if needsRate
    freqHz = resolveDataInfoValue('frameRateHz', explicitRate, inFile, 'normalizeBSLN');
end

if isTrialMode
    mapping = resolveDatEventMapping(Info, SaveFolder);
    if ~(isfield(mapping.eventInfo, 'baselinePeriod') && ~isempty(mapping.eventInfo.baselinePeriod))
        error('normalizeBSLN:MissingBaselinePeriod', ...
            'Trial-mode normalization needs a baseline period in the events.mat of "%s".', SaveFolder);
    end
    nBaseFrames = iResolveTrialBaselineFrames(Nt, freqHz, double(mapping.eventInfo.baselinePeriod));
else
    nBaseFrames = iResolveRecordingBaselineFrames(Nt, freqHz, baselineMode);
end

slabIn = spatialSlabIO('open', inFile, 'Info', Info);
cIn = onCleanup(@() spatialSlabIO('close', slabIn));

% Write through a scratch file so the output only appears once the run has
% completed, and so the input can be the very file the output replaces.
outFile = fullfile(SaveFolder, defaultOutput);
[~, outStem, outExt] = fileparts(outFile);
tmpFile = fullfile(SaveFolder, [outStem, '_writing', outExt]);
cTmp = onCleanup(@() iDeleteIfExists(tmpFile));
slabOut = spatialSlabIO('create', tmpFile, ...
    datHeaderFromInfo(Info, outStem, 'dataClass', 'single'));
cOut = onCleanup(@() spatialSlabIO('close', slabOut));

% Peak memory of a slab: the slab, the normalized copy, and a temporary.
% Measured 2.0x in file mode with the whole file in one chunk (RAM benchmark
% 2026-12-13).
chunkPeakFactor = 2.0;
nChunks = calculateMaxChunkSize(double(Ny) * Nx * Nt * Ne * 4, chunkPeakFactor);
chunkX = max(1, ceil(Nx / nChunks));
nChunks = ceil(Nx / chunkX);

lowBaselineCounts = [0 0];
for c = 1:nChunks
    xIdx = ((c-1) * chunkX + 1):min(c * chunkX, Nx);

    fprintf('Chunk %i/%i [Reading file ...]\n', c, nChunks)
    slab = single(spatialSlabIO('read', slabIn, xIdx));

    fprintf('Chunk %i/%i [Normalizing data ...]\n', c, nChunks)
    % The baseline of every pixel and trial: median over the first frames.
    [slab, chunkCounts] = iNormalizeBlock(slab, nBaseFrames, b_centerAtOne);
    lowBaselineCounts = lowBaselineCounts + chunkCounts;

    fprintf('Chunk %i/%i [Writing to file ...]\n', c, nChunks)
    spatialSlabIO('write', slabOut, xIdx, slab);
    fprintf('Chunk %i/%i [Completed]\n', c, nChunks)
end

spatialSlabIO('finalize', slabOut);
clear cIn cOut; % close both files before the move below

[moveOk, moveMsg] = movefile(tmpFile, outFile, 'f');
assert(moveOk, 'normalizeBSLN:OutputMoveFailed', ...
    'Failed to move "%s" onto "%s": %s', tmpFile, outFile, moveMsg);

iWarnZeroCenteredInput(lowBaselineCounts);
end

function [block, lowBaselineCounts] = iNormalizeBlock(block, nBaseFrames, b_centerAtOne)
%INORMALIZEBLOCK DeltaR/R0 of a Y-X-T or Y-X-T-E block, shared by both input modes.
% The baseline of every pixel (and trial) is the median over the first
% nBaseFrames frames, omitting NaN; a zero baseline is replaced by 1.
%
% LOWBASELINECOUNTS is [traces examined, traces whose baseline is within 3
% times the spread of their baseline frames] (see COUNTLOWBASELINE), measured
% before the baseline is used; it stays [0 0] when fewer than 3 baseline
% frames make the spread meaningless.
baseFrames = block(:, :, 1:nBaseFrames, :);
bsln = median(baseFrames, 3, 'omitnan');
lowBaselineCounts = [0 0];
if nBaseFrames >= 3
    [lowBaselineCounts(1), lowBaselineCounts(2)] = countLowBaseline( ...
        bsln, std(baseFrames, 0, 3, 'omitnan'));
end
clear baseFrames
bsln(bsln == 0) = 1;
block = (block - bsln) ./ bsln;
if b_centerAtOne
    block = block + 1;
end
end

function iWarnZeroCenteredInput(lowBaselineCounts)
%IWARNZEROCENTEREDINPUT Warn once when most baselines divided by are near zero.

warnIfBaselineNearZero('Umitoolbox:normalizeBSLN:ZeroCenteredInput', 'normalizeBSLN', ...
    lowBaselineCounts(1), lowBaselineCounts(2), ...
    ['Apply normalizeBSLN to raw intensities, not to data that were already ' ...
     'normalized (normalizeBSLN, normalizeZScore, normalizeLPF with Normalize = false).']);
end

% =========================================================================
% Helper: normalization of an in-memory Y-X-T or Y-X-T-E array
% =========================================================================
function outData = iNormalizeArray(data, SaveFolder, normalizationMode, baselineMode, b_centerAtOne, explicitRate, dimNames)
%INORMALIZEARRAY Array in, array out; nothing is written to SaveFolder.

if ~isa(data, 'single') || isempty(data) || ~(ndims(data) == 3 || ndims(data) == 4)
    error('normalizeBSLN:UnsupportedInputType', ...
        ['An array input must be a non-empty single-precision Y-X-T or Y-X-T-E ' ...
         'array (got %s, %s). UMT structs and .umt files are not supported.'], ...
        class(data), mat2str(size(data)));
end

[Ny, Nx, Nt, Ne] = size(data);
% MATLAB drops a trailing singleton axis, so an event-split array with a single
% trial (E = 1) arrives as Y-X-T; DimNames (injected by PipelineManager from
% the data) tells it apart from continuous data.
hasE = ndims(data) == 4 || (ndims(data) == 3 && isequal(dimNames, {'Y','X','T','E'}));

if hasE && strcmp(normalizationMode, 'recording')
    ignoredNote = '';
    if ~(ischar(baselineMode) || (isstring(baselineMode) && isscalar(baselineMode)))
        ignoredNote = ' The numeric baselineMode is ignored.';
    end
    warning('normalizeBSLN:RecordingModeOnEventSplit', ...
        ['The input array is event-split (Y-X-T-E): normalizationMode "recording" does ' ...
         'not apply, using "trial" (baseline period of events.mat).%s'], ignoredNote);
    normalizationMode = 'trial';
    baselineMode = 'auto';
end

isTrialMode = strcmp(normalizationMode, 'trial');
if isTrialMode && ~hasE
    if isempty(dimNames)
        reason = ['Its axis layout is unknown: pass ''DimNames'', {''Y'',''X'',''T'',''E''} ' ...
            '(PipelineManager injects it) if it is a single event-split trial (E = 1).'];
    else
        reason = sprintf('Its axes are %s, i.e. continuous data.', strjoin(dimNames, '-'));
    end
    error('normalizeBSLN:TrialModeRequiresEventSplit', ...
        ['Trial-mode normalization needs a Y-X-T-E array, but the input is Y-X-T (%s). ' ...
         '%s Continuous data must be split first with split_data_by_event.'], ...
        mat2str(size(data)), reason);
end

needsRate = isTrialMode || ~(ischar(baselineMode) || (isstring(baselineMode) && isscalar(baselineMode)));
freqHz = NaN;
if needsRate
    % An array has no header: the rate must come from FrameRateHz.
    freqHz = resolveDataInfoValue('frameRateHz', explicitRate, data, 'normalizeBSLN');
end

if isTrialMode
    mapInfo = struct('filePath', 'input data', 'dimNames', {{'Y','X','T','E'}}, ...
        'dimSizes', [Ny, Nx, Nt, Ne]);
    mapping = resolveDatEventMapping(mapInfo, SaveFolder);
    if ~(isfield(mapping.eventInfo, 'baselinePeriod') && ~isempty(mapping.eventInfo.baselinePeriod))
        error('normalizeBSLN:MissingBaselinePeriod', ...
            'Trial-mode normalization needs a baseline period in the events.mat of "%s".', SaveFolder);
    end
    nBaseFrames = iResolveTrialBaselineFrames(Nt, freqHz, double(mapping.eventInfo.baselinePeriod));
else
    nBaseFrames = iResolveRecordingBaselineFrames(Nt, freqHz, baselineMode);
end

[outData, lowBaselineCounts] = iNormalizeBlock(data, nBaseFrames, b_centerAtOne);
iWarnZeroCenteredInput(lowBaselineCounts);
end

function iDeleteIfExists(filePath)
%IDELETEIFEXISTS Remove a scratch file left by a failed run.
if isfile(filePath)
    delete(filePath);
end
end

% =========================================================================
% Helper: Resolve baseline frames for recording mode
% =========================================================================
function nBaseFrames = iResolveRecordingBaselineFrames(nT, freqHz, baselineMode)

if ischar(baselineMode) || (isstring(baselineMode) && isscalar(baselineMode))
    assert(strcmpi(char(string(baselineMode)), 'auto'), ...
        'normalizeBSLN:InvalidBaselineMode', ...
        'baselineMode must be ''auto'' or a positive numeric scalar, got "%s".', ...
        char(string(baselineMode)));
    nBaseFrames = round(0.2 * nT);
else
    nBaseFrames = round(double(baselineMode) * freqHz);
end

nBaseFrames = max(1, nBaseFrames);
nBaseFrames = min(nBaseFrames, nT);
end

% =========================================================================
% Helper: Resolve baseline frames for trial mode
% =========================================================================
function nBaseFrames = iResolveTrialBaselineFrames(trialLen, freqHz, baselinePeriodSec)

nBaseFrames = round(double(baselinePeriodSec) * freqHz);
nBaseFrames = max(1, nBaseFrames);
nBaseFrames = min(nBaseFrames, trialLen);
end
