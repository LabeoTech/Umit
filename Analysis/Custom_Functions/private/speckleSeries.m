function out = speckleSeries(action, spec, varargin)
%SPECKLESERIES Shared engine of RUN_BLOODFLOW and RUN_SPECKLECONTRAST.
%
%   info    = speckleSeries('info', spec)
%   outFile = speckleSeries('run', spec, SaveFolder, data, 'Name', Value, ...)
%
%   Both public functions compute the frame-by-frame speckle contrast K
%   with SPECKLECONTRAST and write a Y-X-T single .dat. They differ only in
%   the quantity written:
%       'Flow' - 1 / (T * K^2), T the exposure time (RUN_BLOODFLOW);
%       'K'    - K itself (RUN_SPECKLECONTRAST; no exposure needed).
%   The optional per-pixel baseline normalization (bNormalize) is the same
%   for both: the pixel's series is divided by its recording mean or by a
%   low-passed baseline.
%
%   spec fields (all char):
%       caller      - Public function name. Error/warning identifiers are
%                     Umitoolbox:<caller>:<condition>.
%       quantity    - 'Flow' or 'K'.
%       outputName  - Name of the .dat written in SaveFolder.
%       version     - pipelineInfo version.
%       description - pipelineInfo description.
%
%   The algorithm, the baseline recipe, and the parameter semantics are
%   documented in the help of RUN_BLOODFLOW and RUN_SPECKLECONTRAST.
%
%   See also RUN_BLOODFLOW, RUN_SPECKLECONTRAST, SPECKLECONTRAST.

switch action
    case 'info'
        out = localPipelineInfo(spec);
    case 'run'
        out = localRun(spec, varargin{:});
    otherwise
        error('Umitoolbox:speckleSeries:UnknownAction', ...
            'Unknown action "%s".', char(string(action)));
end

end

% =========================================================================
% Run
% =========================================================================
function outData = localRun(spec, SaveFolder, data, varargin)

caller = spec.caller;
isFlow = strcmp(spec.quantity, 'Flow');
txt = localTexts(spec.quantity);

% -------------------------------------------------------------------------
% Input parsing
% -------------------------------------------------------------------------
p = inputParser;
p.FunctionName = caller;
addRequired(p, 'SaveFolder', @(x) (ischar(x) || (isstring(x) && isscalar(x))) && isfolder(x));
addRequired(p, 'data');
addParameter(p, 'sType', 'Temporal', ...
    @(x) (ischar(x) || (isstring(x) && isscalar(x))) && ...
    any(strcmpi(char(string(x)), localAllowedSType())));
if isFlow
    addParameter(p, 'ExposureMsec', 'auto', @localIsValidExposure);
end
addParameter(p, 'KernelSize', 5, @localIsValidKernelSize);
addParameter(p, 'bNormalize', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'BaselineCutoffHz', 1/120, ...
    @(x) isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && x >= 0);
parse(p, SaveFolder, data, varargin{:});

SaveFolder = char(string(p.Results.SaveFolder));
sType = lower(char(string(p.Results.sType)));
kernelSize = double(p.Results.KernelSize);
bNormalize = p.Results.bNormalize;
baselineCutoffHz = double(p.Results.BaselineCutoffHz);

assert(ischar(data) || (isstring(data) && isscalar(data)), ...
    localId(caller, 'UnsupportedInputType'), ...
    'Input "data" must be the name or path of a Y-X-T .dat file (arrays are not supported).');

datFile = localResolveDatFile(caller, SaveFolder, char(string(data)));
mdIn = loadMetaData(datFile);
assertDatLayout(mdIn, {{'Y','X','T'}}, caller);

% K does not depend on the exposure time.
exposureSec = NaN;
if isFlow
    exposureSec = localResolveExposure(caller, mdIn, p.Results.ExposureMsec, datFile) / 1000;
end

% The recording-long mean is the baseline when no cutoff is requested; a
% cutoff is only meaningful (and only validated) together with bNormalize.
if bNormalize && baselineCutoffHz > 0
    baselineCutoffHz = localEffectiveBaselineCutoff(caller, baselineCutoffHz, ...
        datAxisSize(mdIn, 'T'), mdIn.frameRateHz);
else
    baselineCutoffHz = 0;
end

fprintf('Calculating %s (%s speckle contrast, kernel size %d)...\n', ...
    txt.what, sType, kernelSize);

outData = localRunDatFile(spec, txt, datFile, mdIn, SaveFolder, ...
    sType, kernelSize, exposureSec, bNormalize, baselineCutoffHz);

fprintf('Finished %s.\n', txt.finished);

end

function outFile = localRunDatFile(spec, txt, datFile, mdIn, SaveFolder, ...
    sType, kernelSize, exposureSec, bNormalize, baselineCutoffHz)
%LOCALRUNDATFILE Chunked, file-backed computation of the K or flow series.
%
%   baselineCutoffHz is 0 for the recording-mean baseline, else the
%   (already validated) cutoff of the low-pass baseline used by bNormalize.

quantity = spec.quantity;
Ny = datAxisSize(mdIn, 'Y');
Nx = datAxisSize(mdIn, 'X');
Nt = datAxisSize(mdIn, 'T');

% Compute through a fixed-name scratch file, then move it onto the declared
% output so re-runs overwrite the same file.
outFile = fullfile(SaveFolder, spec.outputName);
[~, baseName] = fileparts(spec.outputName);
scratchFile = fullfile(SaveFolder, [baseName '_compute.dat']);

slabIn = spatialSlabIO('open', datFile, 'Info', mdIn);
cIn = onCleanup(@() spatialSlabIO('close', slabIn));

slabOut = spatialSlabIO('create', scratchFile, ...
    datHeaderFromInfo(mdIn, baseName, 'dataClass', 'single'));
cOut = onCleanup(@() spatialSlabIO('close', slabOut));

totalBytes = Ny * Nx * Nt * getByteSize('single');

switch sType
    case 'spatial'
        % Pass 1: temporal mean.
        fprintf('Pass 1/%d - Calculating temporal mean...\n', 2 + bNormalize)
        nChunks = calculateMaxChunkSize(totalBytes, 4, .1);
        chunkT = ceil(Nt / nChunks);
        nChunks = ceil(Nt / chunkT);

        sumData = zeros(Ny, Nx, 'double');
        countData = zeros(Ny, Nx, 'double');
        lastPct = -1;
        fprintf('0%% ');
        for c = 1:nChunks
            [slab, ~] = localReadInputFrames(slabIn, c, chunkT, Nt);
            sumData = sumData + sum(slab, 3, 'omitnan');
            countData = countData + sum(~isnan(slab), 3);
            lastPct = localPrintProgress(c, nChunks, lastPct);
        end
        meanData = sumData ./ countData;
        clear sumData countData slab

        % Pass 2: per-frame spatial contrast (and flow). The per-pixel mean
        % of the written series needed by the recording-mean baseline is
        % accumulated from the written values.
        fprintf('\nPass 2/%d - Calculating %s...\n', 2 + bNormalize, txt.pass2)
        nChunks = calculateMaxChunkSize(totalBytes, 20, .1);
        chunkT = ceil(Nt / nChunks);
        nChunks = ceil(Nt / chunkT);

        bMeanBaseline = bNormalize && baselineCutoffHz == 0;
        sumSeries = zeros(Ny, Nx, 'double');
        countSeries = zeros(Ny, Nx, 'double');
        lastPct = -1;
        fprintf('0%% ');
        for c = 1:nChunks
            [slab, tStart] = localReadInputFrames(slabIn, c, chunkT, Nt);
            slab = speckleContrast(slab, meanData, 'spatial', kernelSize);
            slab = localQuantityFromContrast(slab, quantity, exposureSec);
            if bMeanBaseline
                sumSeries = sumSeries + sum(double(slab), 3, 'omitnan');
                countSeries = countSeries + sum(~isnan(slab), 3);
            end

            spatialSlabIO('write', slabOut, 1:Nx, slab, tStart:tStart + size(slab, 3) - 1);
            lastPct = localPrintProgress(c, nChunks, lastPct);
        end

        % Pass 3 (bNormalize only): divide by the per-pixel baseline.
        if bMeanBaseline
            % Recording-mean baseline: time chunks, as pass 2.
            fprintf('\nPass 3/3 - Normalizing %s by its temporal mean...\n', txt.noun)
            meanSeries = sumSeries ./ countSeries;
            clear sumSeries countSeries

            lastPct = -1;
            fprintf('0%% ');
            for c = 1:nChunks
                [slab, tStart] = localReadInputFrames(slabOut, c, chunkT, Nt);
                slab = single(slab ./ meanSeries);

                spatialSlabIO('write', slabOut, 1:Nx, slab, tStart:tStart + size(slab, 3) - 1);
                lastPct = localPrintProgress(c, nChunks, lastPct);
            end
        elseif bNormalize
            % Low-pass baseline: needs the full time course of each pixel,
            % so the scratch file is processed in X slabs.
            fprintf('\nPass 3/3 - Normalizing %s by its %.4g Hz baseline...\n', ...
                txt.noun, baselineCutoffHz)
            nChunksX = calculateMaxChunkSize(totalBytes, 16, .1);
            chunkX = ceil(Nx / nChunksX);
            nChunksX = ceil(Nx / chunkX);

            lastPct = -1;
            fprintf('0%% ');
            for c = 1:nChunksX
                xIdx = (c-1) * chunkX + 1 : min(c * chunkX, Nx);
                slab = spatialSlabIO('read', slabOut, xIdx);
                slab = localNormalizeByBaseline(slab, baselineCutoffHz, mdIn.frameRateHz);
                spatialSlabIO('write', slabOut, xIdx, slab);
                lastPct = localPrintProgress(c, nChunksX, lastPct);
            end
        end

    case 'temporal'
        % Single pass over X slabs: each slab holds the full time course.
        fprintf('Calculating %s...\n', txt.pass2)
        nChunks = calculateMaxChunkSize(totalBytes, 24, .15);
        chunkX = ceil(Nx / nChunks);
        nChunks = ceil(Nx / chunkX);

        lastPct = -1;
        fprintf('0%% ');
        for c = 1:nChunks
            xStart = (c-1) * chunkX + 1;
            xEnd = min(xStart + chunkX - 1, Nx);
            xIdx = xStart:xEnd;

            slab = double(spatialSlabIO('read', slabIn, xIdx));
            slab = speckleContrast(slab, mean(slab, 3, 'omitnan'), 'temporal', kernelSize);
            slab = localQuantityFromContrast(slab, quantity, exposureSec);
            if bNormalize
                % The slab holds the full time course of its pixels.
                slab = localNormalizeByBaseline(slab, baselineCutoffHz, mdIn.frameRateHz);
            end
            spatialSlabIO('write', slabOut, xIdx, slab);
            lastPct = localPrintProgress(c, nChunks, lastPct);
        end
end
fprintf('\n');

spatialSlabIO('finalize', slabOut);
clear cIn cOut % close both files before replacing the declared output

[moveOk, moveMsg] = movefile(scratchFile, outFile, 'f');
assert(moveOk, localId(spec.caller, 'OutputMoveFailed'), ...
    'Failed to move "%s" onto "%s": %s', scratchFile, outFile, moveMsg);

end

function [slab, tStart] = localReadInputFrames(slabIn, c, chunkT, Nt)
%LOCALREADINPUTFRAMES Read one temporal chunk of frames as double.
%
% Used on the input and, through its create handle, on this function's
% own scratch output.

tStart = (c-1) * chunkT + 1;
tEnd = min(tStart + chunkT - 1, Nt);
slab = double(spatialSlabIO('read', slabIn, 1:slabIn.Nx, tStart:tEnd));
slab = reshape(slab, slabIn.Ny, slabIn.Nx, tEnd - tStart + 1);

end

function out = localQuantityFromContrast(K, quantity, exposureSec)
%LOCALQUANTITYFROMCONTRAST Convert K to the written quantity.
%
%   K <= 0 and non-finite K are NaN for both quantities. 'Flow' is
%   1/(T*K^2); 'K' is K itself (single).

K = single(K);
K(~isfinite(K) | K <= 0) = NaN;
if strcmp(quantity, 'K')
    out = K;
    return
end
out = 1 ./ (single(exposureSec) .* K.^2);
out(~isfinite(out)) = NaN;          % K so small that K^2 underflows in single

end

function series = localNormalizeByBaseline(series, cutoffHz, frameRateHz)
%LOCALNORMALIZEBYBASELINE Divide the series of each pixel by its own baseline.
%
%   series is Y x X x T (all frames of its pixels). cutoffHz == 0 uses the
%   per-pixel temporal mean (NaN samples ignored); cutoffHz > 0 uses the
%   low-passed baseline of LOCALLOWPASSBASELINE. NaN samples stay NaN; for
%   the baseline only, they are interpolated.

szSeries = size(series);
series = double(series);
if cutoffHz == 0
    series = single(series ./ mean(series, 3, 'omitnan'));
    return
end

Nt = szSeries(3);
Z = reshape(series, [], Nt).';                     % T x pixels
clear series
if any(isnan(Z), 'all')
    Zfill = fillmissing(Z, 'linear', 1, 'EndValues', 'nearest');
    Zfill(~isfinite(Zfill)) = 0;      % pixels without two valid samples: no baseline (NaN output)
else
    Zfill = Z;
end
B = localLowpassBaseline(Zfill, cutoffHz, frameRateHz);
clear Zfill
B(B <= 0) = NaN;
series = single(reshape((Z ./ B).', szSeries));

end

function B = localLowpassBaseline(Z, cutoffHz, frameRateHz)
%LOCALLOWPASSBASELINE Zero-phase 4th-order Butterworth low-pass of each column.
%
%   Z is T x pixels (double, finite). Samples above 10 x the pixel's median
%   are clipped. The series is extended on both sides by an odd reflection
%   of one cutoff period (about the mean of the first/last 5% of a period),
%   block-averaged to about max(1 Hz, 50 x cutoff), filtered, and
%   interpolated back to the frame times. Without room to decimate
%   (blk == 1) the frame-rate series is filtered directly.

Nt = size(Z, 1);
nPix = size(Z, 2);

% Rare very large samples (for flow, a window with almost no variance makes
% 1/K^2 huge; for K, a window with a near-zero positive mean) would raise
% the baseline for tens of seconds around them: for the baseline only,
% samples above 10 times the median of the pixel are clipped (the output
% keeps its own values).
Z = min(Z, 10 * median(Z, 1));

blk = max(1, floor(frameRateHz / max(1, 50 * cutoffHz)));
period = round(frameRateHz / cutoffHz);
padLen = min(period, Nt - 1);
if blk > 1
    padLen = min(ceil(padLen / blk) * blk, floor((Nt - 1) / blk) * blk);
end
% Odd reflection about the mean of the first (last) 5% of a period: it keeps
% the trend at the ends, but a single noisy sample no longer sets the level.
nEdge = min(Nt, max(1, round(0.05 * period)));
Zp = [2 * mean(Z(1:nEdge, :), 1) - flipud(Z(2:padLen + 1, :)); ...
      Z; ...
      2 * mean(Z(end - nEdge + 1:end, :), 1) - flipud(Z(end - padLen:end - 1, :))];

filt = design(fdesign.lowpass('N,F3dB', 4, cutoffHz, frameRateHz / blk), 'butter');
if blk == 1
    Bp = filtfilt(filt.sosMatrix, filt.ScaleValues, Zp);
    B = Bp(padLen + 1:padLen + Nt, :);
    return
end

nBlk = floor(size(Zp, 1) / blk);
Zd = reshape(mean(reshape(Zp(1:nBlk * blk, :), blk, nBlk, nPix), 1), nBlk, nPix);
clear Zp
Bd = filtfilt(filt.sosMatrix, filt.ScaleValues, Zd);
blockCenter = (0:nBlk - 1).' * blk + (blk + 1) / 2;   % in padded-frame units
B = interp1(blockCenter, Bd, (padLen + 1:padLen + Nt).', 'linear', 'extrap');

end

function cutoffHz = localEffectiveBaselineCutoff(caller, cutoffHz, nFrames, frameRateHz)
%LOCALEFFECTIVEBASELINECUTOFF Validate the baseline cutoff against the recording.
%
%   A recording shorter than 1.5 periods of the cutoff cannot support the
%   baseline, so the cutoff is raised to 1.5 / duration, with a warning.

assert(~isempty(which('filtfilt')), ...
    localId(caller, 'MissingSignalProcessingToolbox'), ...
    ['A BaselineCutoffHz > 0 needs the Signal Processing Toolbox (filtfilt, ' ...
     'fdesign). Set BaselineCutoffHz to 0 to divide by the temporal mean.']);
assert(isfinite(frameRateHz) && frameRateHz > 0, ...
    localId(caller, 'MissingFrameRate'), ...
    'A BaselineCutoffHz > 0 needs the frame rate of the input file header.');
assert(cutoffHz < frameRateHz / 2, ...
    localId(caller, 'InvalidCutoff'), ...
    'BaselineCutoffHz (%g Hz) must be below the Nyquist frequency (%g Hz).', ...
    cutoffHz, frameRateHz / 2);

durationSec = double(nFrames) / double(frameRateHz);
if durationSec < 1.5 / cutoffHz
    raisedHz = 1.5 / durationSec;
    assert(raisedHz < frameRateHz / 2, ...
        localId(caller, 'InvalidCutoff'), ...
        ['The recording (%d frames, %g s) is too short for a baseline ' ...
         'cutoff; set BaselineCutoffHz to 0.'], nFrames, durationSec);
    warning(localId(caller, 'BaselineCutoffRaised'), ...
        ['BaselineCutoffHz (%g Hz, a %g s period) is raised to %g Hz: the ' ...
         'recording (%d frames at %g Hz = %g s) is shorter than 1.5 periods, ' ...
         'so the cutoff is set to 1.5 / duration.'], ...
        cutoffHz, 1 / cutoffHz, raisedHz, nFrames, frameRateHz, durationSec);
    cutoffHz = raisedHz;
end

end

function exposureMsec = localResolveExposure(caller, mdIn, exposureOpt, datFile)
%LOCALRESOLVEEXPOSURE Return the exposure time in milliseconds.

exposureMsec = localNumericExposure(exposureOpt);
if ~isempty(exposureMsec)
    return
end
% exposureMsec is the file's own exposure (the speckle exposure for
% speckle data); NaN when unknown.
if isfield(mdIn, 'exposureMsec') && ~isempty(mdIn.exposureMsec) && ~isnan(mdIn.exposureMsec)
    exposureMsec = double(mdIn.exposureMsec);
end

assert(~isempty(exposureMsec) && isscalar(exposureMsec) && ...
    isfinite(exposureMsec) && exposureMsec > 0, ...
    localId(caller, 'MissingExposure'), ...
    ['Could not resolve a positive exposure time from the metadata of "%s". ' ...
     'Set the "ExposureMsec" parameter explicitly.'], datFile);

end

function datFile = localResolveDatFile(caller, SaveFolder, fileName)
%LOCALRESOLVEDATFILE Resolve a .dat basename/filename against SaveFolder.

[~, ~, ext] = fileparts(fileName);
assert(isempty(ext) || strcmpi(ext, '.dat'), ...
    localId(caller, 'UnsupportedInputFile'), ...
    'Unsupported input file extension "%s". Only .dat files are supported.', ext);
if isempty(ext)
    fileName = [fileName '.dat'];
end

datFile = fileName;
if ~isfile(datFile)
    datFile = fullfile(SaveFolder, fileName);
end

assert(isfile(datFile), ...
    localId(caller, 'FileNotFound'), ...
    'Speckle .dat file not found: "%s".', fileName);

end

function tf = localIsValidKernelSize(x)
%LOCALISVALIDKERNELSIZE Accept an odd integer scalar >= 3.

tf = isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && ...
    x >= 3 && x == round(x) && mod(x, 2) == 1;

end

function tf = localIsValidExposure(x)
%LOCALISVALIDEXPOSURE Accept 'auto' or a finite positive scalar.
%
%   Numeric text (e.g. '10') is accepted too: the PipelineManager dialog
%   edits this mixed 'auto'/number parameter in a text field.

isText = ischar(x) || (isstring(x) && isscalar(x));
tf = (isText && strcmpi(strtrim(char(string(x))), 'auto')) || ...
    ~isempty(localNumericExposure(x));

end

function exposureMsec = localNumericExposure(x)
%LOCALNUMERICEXPOSURE Positive finite exposure from a number or numeric text.
%
%   Returns [] when X is 'auto' or not a valid positive number.

exposureMsec = [];
if ischar(x) || (isstring(x) && isscalar(x))
    x = str2double(char(string(x)));
end
if isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && x > 0
    exposureMsec = double(x);
end

end

function lastPct = localPrintProgress(c, nChunks, lastPct)
%LOCALPRINTPROGRESS Print integer percent progress when it changes.

pct = floor(100 * c / nChunks);
if pct ~= lastPct
    fprintf('%d%% ', pct);
    lastPct = pct;
end

end

function id = localId(caller, condition)
%LOCALID Error/warning identifier of the public function CALLER.

id = sprintf('Umitoolbox:%s:%s', caller, condition);

end

function allowed = localAllowedSType()
%LOCALALLOWEDSTYPE Allowed speckle contrast modes.

allowed = {'Spatial', 'Temporal'};

end

function txt = localTexts(quantity)
%LOCALTEXTS User-facing wording of the console messages and pipelineInfo.

switch quantity
    case 'Flow'
        txt.what = 'blood flow';
        txt.finished = 'Blood Flow';
        txt.noun = 'flow';
        txt.pass2 = 'speckle contrast and flow';
        txt.outputDescription = ['Blood-flow output (1/s, or relative if bNormalize): ' ...
            'a single Y-X-T .dat image time series.'];
    case 'K'
        txt.what = 'speckle contrast';
        txt.finished = 'Speckle Contrast';
        txt.noun = 'contrast';
        txt.pass2 = 'speckle contrast';
        txt.outputDescription = ['Speckle-contrast output (K, unitless, or relative if ' ...
            'bNormalize): a single Y-X-T .dat image time series.'];
    otherwise
        error('Umitoolbox:speckleSeries:UnknownQuantity', ...
            'Unknown quantity "%s".', quantity);
end

end

% =========================================================================
% pipelineInfo
% =========================================================================
function info = localPipelineInfo(spec)

isFlow = strcmp(spec.quantity, 'Flow');
txt = localTexts(spec.quantity);

info = PipelineManager.createPipelineInfo(spec.caller, spec.description);
info.version = spec.version;

info = PipelineManager.addInput(info, ...
    'SaveFolder', ...
    'SaveFolder', ...
    'Folder containing the speckle input and metadata.', ...
    'kind', 'input', ...
    'position', 1, ...
    'callType', 'positional', ...
    'isData', false);

info = PipelineManager.addInput(info, ...
    'data', ...
    'ImageTimeSeries', ...
    'Y-X-T speckle .dat file.', ...
    'kind', 'input', ...
    'position', 2, ...
    'callType', 'positional', ...
    'isData', true, ...
    'supportsFile', true, ...
    'dataMode', 'file');

pos = 3;
info = PipelineManager.addInput(info, ...
    'sType', ...
    'parameter', ...
    'Speckle contrast mode (spatial disk or temporal window).', ...
    'kind', 'parameter', ...
    'position', pos, ...
    'callType', 'namevalue', ...
    'default', 'Temporal', ...
    'allowed', localAllowedSType(), ...
    'dataType', 'char');
pos = pos + 1;

if isFlow
    info = PipelineManager.addInput(info, ...
        'ExposureMsec', ...
        'parameter', ...
        'Exposure time in ms. "auto" reads it from the file metadata.', ...
        'kind', 'parameter', ...
        'position', pos, ...
        'callType', 'namevalue', ...
        'default', 'auto', ...
        'allowed', {'auto', [0 Inf]});
    pos = pos + 1;
end

info = PipelineManager.addInput(info, ...
    'KernelSize', ...
    'parameter', ...
    'Contrast window size (odd, >= 3): disk of diameter N (Spatial) or N frames (Temporal).', ...
    'kind', 'parameter', ...
    'position', pos, ...
    'callType', 'namevalue', ...
    'default', 5, ...
    'allowed', [3 Inf], ...
    'dataType', 'numeric');
pos = pos + 1;

info = PipelineManager.addInput(info, ...
    'bNormalize', ...
    'parameter', ...
    sprintf(['If true, divide the %s of each pixel by its own baseline ' ...
             '(relative %s); see BaselineCutoffHz.'], txt.noun, txt.noun), ...
    'kind', 'parameter', ...
    'position', pos, ...
    'callType', 'namevalue', ...
    'default', false, ...
    'allowed', [true false], ...
    'dataType', 'logical');
pos = pos + 1;

info = PipelineManager.addInput(info, ...
    'BaselineCutoffHz', ...
    'parameter', ...
    sprintf(['Cut-off (Hz) of the low-pass baseline used by bNormalize. 0 = ' ...
             'per-pixel temporal mean of the whole recording. Removes %s ' ...
             'changes slower than about 1/cutoff; raised, with a warning, ' ...
             'for recordings shorter than 1.5 periods.'], txt.noun), ...
    'kind', 'parameter', ...
    'position', pos, ...
    'callType', 'namevalue', ...
    'default', 1/120, ...
    'allowed', [0 Inf], ...
    'dataType', 'numeric');

% Optional: the .dat layouts this input accepts (see assertDatLayout), so that preflight
% can report a step whose input will have other axes before the run.
info = PipelineManager.addAcceptedLayouts(info, 'data', {'YXT'});

info = PipelineManager.addOutput(info, ...
    'outData', ...
    'ImageTimeSeries', ...
    'data', ...
    txt.outputDescription, ...
    spec.outputName, ...
    1, ...
    'isData', true, ...
    'saveFileName', spec.outputName);

end
