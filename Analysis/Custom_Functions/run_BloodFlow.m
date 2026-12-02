function outData = run_BloodFlow(SaveFolder, data, varargin)
%RUN_BLOODFLOW Estimate time-resolved blood flow from raw speckle data.
%
%   outData = run_BloodFlow(SaveFolder, data)
%   outData = run_BloodFlow(SaveFolder, data, 'Name', Value, ...)
%   info    = run_BloodFlow('pipelineInfo')
%
%   This function computes a Laser Speckle Contrast Image (LSCI) frame by
%   frame, without averaging the contrast over time. The input Y-X-T shape
%   is therefore preserved. Blood flow is estimated from the speckle
%   contrast K as:
%
%       Flow = 1 / (T * K^2)
%
%   where T is the camera exposure time in seconds. The output unit is 1/s
%   (relative, unitless, when bNormalize is true).
%
%   Algorithm:
%       1) Speckle contrast K = std / mean, with the standard deviation and
%          the mean taken over the SAME window w:
%            'Spatial'  - a disk of diameter KernelSize, frame by frame, on
%                         the intensity of each pixel divided by its own
%                         recording mean n = I / mean_t(I) - 1 (this
%                         removes the static spatial structure: fixed
%                         pattern, static speckle, illumination gradient):
%                             K = std_w(n) / (1 + mean_w(n))
%            'Temporal' - KernelSize consecutive frames of one pixel:
%                             K = std_t(I) / mean_t(I)
%          Both use symmetric padding at the borders and N-1 normalization.
%          Because the denominator is local, K does not follow a slow change
%          of the illumination (for example the laser warming up): a gain
%          g(t) cancels in the ratio. A window whose mean is <= 0 gives NaN.
%       2) K is converted to flow with 1/(T*K^2). Pixels with K <= 0 or a
%          non-finite K are set to NaN.
%       3) Optional (bNormalize): the flow of each pixel is divided by its
%          own baseline, which gives relative flow around 1:
%            BaselineCutoffHz = 0 - the per-pixel temporal mean of the whole
%                                   recording (NaN samples ignored);
%            BaselineCutoffHz > 0 - a slow baseline that follows drifts
%                                   (4th-order Butterworth low-pass, zero
%                                   phase, as NORMALIZELPF). It is computed
%                                   on a block-averaged copy of the time
%                                   course (about 1 Hz, or 50 times the
%                                   cutoff if higher) and interpolated back
%                                   (within 0.2% of the full-rate baseline
%                                   on smooth data).
%
%   Baseline notes:
%       - Only for the baseline, samples above 10 times the median flow of
%         the pixel are clipped (rare very large values of 1/K^2, common
%         with few-frame temporal windows, would otherwise raise the
%         baseline for tens of seconds); the output itself is not clipped.
%       - The ends of the recording are extended by an odd reflection of one
%         period about the mean of the first (last) 5% of a period: the
%         trend of a warm-up is kept, but one noisy sample does not set the
%         level. Expect a per-pixel baseline error of a few percent over the
%         first and last 30 s.
%       - The baseline removes every flow change slower than about
%         1/BaselineCutoffHz. At 1/120 Hz a 2 s response is kept, a 10 s
%         response is kept at about 85%, a 30 s response at about 50% and a
%         60 s response at about 25%. Use 0 for slow-response analyses.
%       - The first seconds of a recording (about one time constant, 20 s at
%         1/120 Hz) are the least reliable part of the baseline.
%       - A recording shorter than 1.5 periods (180 s at 1/120 Hz) cannot
%         support the baseline: the cutoff is raised to 1.5 / duration with
%         a warning (Umitoolbox:run_BloodFlow:BaselineCutoffRaised).
%       - A cutoff above the Nyquist frequency is an error
%         (Umitoolbox:run_BloodFlow:InvalidCutoff). A cutoff > 0 needs the
%         Signal Processing Toolbox (FILTFILT, FDESIGN).
%
%   Numerical notes:
%       The normalized intensity is close to 1 while K can be as small as
%       1e-5, so a naive local variance loses most of its significant
%       digits to cancellation. K is therefore computed in double precision
%       on the intensity centered on 0 (the std is unchanged by the shift).
%       The spatial window moments come from two IMFILTER calls (the same
%       numbers as STDFILT plus a window mean, at the cost of STDFILT alone),
%       the temporal ones from MOVSTD/MOVMEAN. A variance that cannot be
%       told from rounding error is treated as 0 (NaN flow). The output is
%       single.
%
%   Compatibility:
%       Version 3.0.0. K now uses the window mean as denominator (it
%       differed by about 1% from the recording-mean version on a 2026-11
%       recording, and no longer follows slow illumination drift), and
%       bNormalize now defaults to a 1/120 Hz baseline. K is computed by
%       SPECKLECONTRAST, the same function SPECKLEMAPPING uses. ANA_SPECKLE
%       has its own contrast (smoothed window mean and std) and flow model and
%       is unchanged.
%
%   Inputs:
%       SaveFolder - Folder of the speckle file and of the .dat output.
%       data       - Name of a Y-X-T speckle .dat file (looked up in
%                    SaveFolder, or used as-is when it is a full path).
%                    The file is processed in chunks and the exposure time is
%                    resolved from its header. Arrays and other layouts are
%                    not supported.
%
%   Name-Value parameters:
%       sType           - Speckle contrast mode.
%                         Allowed: 'Spatial', 'Temporal'
%                         Default: 'Temporal'
%       ExposureMsec    - Exposure time in milliseconds. 'auto' reads
%                         ExposureSpeckleMsec (or ExposureMsec) from the
%                         file metadata. A positive number overrides it.
%                         Default: 'auto'
%       KernelSize      - Size of the contrast window: a disk inscribed in
%                         a KernelSize x KernelSize square, i.e.
%                         fspecial('disk', (KernelSize-1)/2) > 0
%                         ('Spatial'), or KernelSize frames ('Temporal').
%                         Odd integer >= 3 (an odd window is required; a
%                         size of 1 gives K = 0).
%                         Default: 5
%       bNormalize      - Logical scalar. If true, divide the flow of each
%                         pixel by its own baseline (output becomes relative
%                         flow, unitless); see BaselineCutoffHz.
%                         Default: false
%       BaselineCutoffHz - Cutoff (Hz) of the low-pass baseline used by
%                         bNormalize. 0 divides by the per-pixel temporal
%                         mean of the whole recording. Ignored when
%                         bNormalize is false. Raised, with a warning, for
%                         recordings shorter than 1.5 periods.
%                         Default: 1/120 (0.0083 Hz)
%
%   Output:
%       outData    - Full path to the Y-X-T BloodFlow.dat output in
%                    SaveFolder (single precision, same axes and rate as the
%                    input).
%
%   See also SPECKLECONTRAST (the K computation, shared with SPECKLEMAPPING),
%   SPECKLEMAPPING, RUN_ANA_SPECKLE, NORMALIZELPF.

% Default output for pipeline management.
default_Output = 'BloodFlow.dat';

allowedSType = {'Spatial', 'Temporal'};

% -------------------------------------------------------------------------
% pipelineInfo query
% -------------------------------------------------------------------------
if nargin == 1 && (ischar(SaveFolder) || (isstring(SaveFolder) && isscalar(SaveFolder))) ...
        && strcmpi(strtrim(char(string(SaveFolder))), 'pipelineInfo')
    outData = localPipelineInfo();
    return
end

% -------------------------------------------------------------------------
% Input parsing
% -------------------------------------------------------------------------
p = inputParser;
p.FunctionName = mfilename;
addRequired(p, 'SaveFolder', @(x) (ischar(x) || (isstring(x) && isscalar(x))) && isfolder(x));
addRequired(p, 'data');
addParameter(p, 'sType', 'Temporal', ...
    @(x) (ischar(x) || (isstring(x) && isscalar(x))) && ...
    any(strcmpi(char(string(x)), allowedSType)));
addParameter(p, 'ExposureMsec', 'auto', @localIsValidExposure);
addParameter(p, 'KernelSize', 5, @localIsValidKernelSize);
addParameter(p, 'bNormalize', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'BaselineCutoffHz', 1/120, ...
    @(x) isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && x >= 0);
parse(p, SaveFolder, data, varargin{:});

SaveFolder = char(string(p.Results.SaveFolder));
sType = lower(char(string(p.Results.sType)));
exposureOpt = p.Results.ExposureMsec;
kernelSize = double(p.Results.KernelSize);
bNormalize = p.Results.bNormalize;
baselineCutoffHz = double(p.Results.BaselineCutoffHz);

assert(ischar(data) || (isstring(data) && isscalar(data)), ...
    'Umitoolbox:run_BloodFlow:UnsupportedInputType', ...
    'Input "data" must be the name or path of a Y-X-T .dat file (arrays are not supported).');

datFile = localResolveDatFile(SaveFolder, char(string(data)));
mdIn = loadMetaData(datFile);
assertDatLayout(mdIn, {{'Y','X','T'}}, 'run_BloodFlow');

exposureSec = localResolveExposure(mdIn, exposureOpt, datFile) / 1000;

% The recording-long mean is the baseline when no cutoff is requested; a
% cutoff is only meaningful (and only validated) together with bNormalize.
if bNormalize && baselineCutoffHz > 0
    baselineCutoffHz = localEffectiveBaselineCutoff(baselineCutoffHz, ...
        datAxisSize(mdIn, 'T'), mdIn.frameRateHz);
else
    baselineCutoffHz = 0;
end

fprintf('Calculating blood flow (%s speckle contrast, kernel size %d)...\n', ...
    sType, kernelSize);

outData = localRunDatFile(datFile, mdIn, SaveFolder, default_Output, ...
    sType, kernelSize, exposureSec, bNormalize, baselineCutoffHz);

fprintf('Finished Blood Flow.\n');

    % =====================================================================
    % Local pipelineInfo factory (nested, shares allowedSType and
    % default_Output with the parent scope instead of redefining them)
    % =====================================================================
    function info = localPipelineInfo()

        info = PipelineManager.createPipelineInfo( ...
            mfilename, ...
            'Estimate time-resolved blood flow (1/(T*K^2)) from speckle contrast.');
        info.version = '3.0.0';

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

        info = PipelineManager.addInput(info, ...
            'sType', ...
            'parameter', ...
            'Speckle contrast mode (spatial disk or temporal window).', ...
            'kind', 'parameter', ...
            'position', 3, ...
            'callType', 'namevalue', ...
            'default', 'Temporal', ...
            'allowed', allowedSType, ...
            'dataType', 'char');

        info = PipelineManager.addInput(info, ...
            'ExposureMsec', ...
            'parameter', ...
            'Exposure time in ms. "auto" reads it from the file metadata.', ...
            'kind', 'parameter', ...
            'position', 4, ...
            'callType', 'namevalue', ...
            'default', 'auto', ...
            'allowed', {'auto', [0 Inf]});

        info = PipelineManager.addInput(info, ...
            'KernelSize', ...
            'parameter', ...
            'Contrast window size (odd, >= 3): disk of diameter N (Spatial) or N frames (Temporal).', ...
            'kind', 'parameter', ...
            'position', 5, ...
            'callType', 'namevalue', ...
            'default', 5, ...
            'allowed', [3 Inf], ...
            'dataType', 'numeric');

        info = PipelineManager.addInput(info, ...
            'bNormalize', ...
            'parameter', ...
            ['If true, divide the flow of each pixel by its own baseline ' ...
             '(relative flow); see BaselineCutoffHz.'], ...
            'kind', 'parameter', ...
            'position', 6, ...
            'callType', 'namevalue', ...
            'default', false, ...
            'allowed', [true false], ...
            'dataType', 'logical');

        info = PipelineManager.addInput(info, ...
            'BaselineCutoffHz', ...
            'parameter', ...
            ['Cut-off (Hz) of the low-pass baseline used by bNormalize. 0 = ' ...
             'per-pixel temporal mean of the whole recording. Removes flow ' ...
             'changes slower than about 1/cutoff; raised, with a warning, ' ...
             'for recordings shorter than 1.5 periods.'], ...
            'kind', 'parameter', ...
            'position', 7, ...
            'callType', 'namevalue', ...
            'default', 1/120, ...
            'allowed', [0 Inf], ...
            'dataType', 'numeric');

        info = PipelineManager.addOutput(info, ...
            'outData', ...
            {'ImageTimeSeries', 'ProcessedData'}, ...
            'data', ...
            'Blood-flow output (1/s, or relative if bNormalize): a single Y-X-T .dat image time series.', ...
            default_Output, ...
            1, ...
            'isData', true, ...
            'saveFileName', default_Output);
    end

end

% =========================================================================
% Local functions
% =========================================================================
function outFile = localRunDatFile(datFile, mdIn, SaveFolder, default_Output, ...
    sType, kernelSize, exposureSec, bNormalize, baselineCutoffHz)
%LOCALRUNDATFILE Chunked, file-backed blood-flow computation.
%
%   baselineCutoffHz is 0 for the recording-mean baseline, else the
%   (already validated) cutoff of the low-pass baseline used by bNormalize.

Ny = datAxisSize(mdIn, 'Y');
Nx = datAxisSize(mdIn, 'X');
Nt = datAxisSize(mdIn, 'T');

% Compute through a fixed-name scratch file, then move it onto the declared
% output so re-runs overwrite the same file.
outFile = fullfile(SaveFolder, default_Output);
[~, baseName] = fileparts(default_Output);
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

        % Pass 2: per-frame spatial contrast and flow. The per-pixel flow
        % mean needed by the recording-mean baseline is accumulated from the
        % written values.
        fprintf('\nPass 2/%d - Calculating speckle contrast and flow...\n', 2 + bNormalize)
        nChunks = calculateMaxChunkSize(totalBytes, 20, .1);
        chunkT = ceil(Nt / nChunks);
        nChunks = ceil(Nt / chunkT);

        bMeanBaseline = bNormalize && baselineCutoffHz == 0;
        sumFlow = zeros(Ny, Nx, 'double');
        countFlow = zeros(Ny, Nx, 'double');
        lastPct = -1;
        fprintf('0%% ');
        for c = 1:nChunks
            [slab, tStart] = localReadInputFrames(slabIn, c, chunkT, Nt);
            slab = speckleContrast(slab, meanData, 'spatial', kernelSize);
            slab = localFlowFromContrast(slab, exposureSec);
            if bMeanBaseline
                sumFlow = sumFlow + sum(double(slab), 3, 'omitnan');
                countFlow = countFlow + sum(~isnan(slab), 3);
            end

            spatialSlabIO('write', slabOut, 1:Nx, slab, tStart:tStart + size(slab, 3) - 1);
            lastPct = localPrintProgress(c, nChunks, lastPct);
        end

        % Pass 3 (bNormalize only): divide by the per-pixel baseline.
        if bMeanBaseline
            % Recording-mean baseline: time chunks, as pass 2.
            fprintf('\nPass 3/3 - Normalizing flow by its temporal mean...\n')
            meanFlow = sumFlow ./ countFlow;
            clear sumFlow countFlow

            lastPct = -1;
            fprintf('0%% ');
            for c = 1:nChunks
                [slab, tStart] = localReadInputFrames(slabOut, c, chunkT, Nt);
                slab = single(slab ./ meanFlow);

                spatialSlabIO('write', slabOut, 1:Nx, slab, tStart:tStart + size(slab, 3) - 1);
                lastPct = localPrintProgress(c, nChunks, lastPct);
            end
        elseif bNormalize
            % Low-pass baseline: needs the full time course of each pixel,
            % so the scratch file is processed in X slabs.
            fprintf('\nPass 3/3 - Normalizing flow by its %.4g Hz baseline...\n', baselineCutoffHz)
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
        disp('Calculating speckle contrast and flow...')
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
            slab = localFlowFromContrast(slab, exposureSec);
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
assert(moveOk, 'Umitoolbox:run_BloodFlow:OutputMoveFailed', ...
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

function flow = localFlowFromContrast(K, exposureSec)
%LOCALFLOWFROMCONTRAST Convert speckle contrast to flow as 1/(T*K^2).

K = single(K);
K(~isfinite(K) | K <= 0) = NaN;
flow = 1 ./ (single(exposureSec) .* K.^2);
flow(~isfinite(flow)) = NaN;          % K so small that K^2 underflows in single

end

function flow = localNormalizeByBaseline(flow, cutoffHz, frameRateHz)
%LOCALNORMALIZEBYBASELINE Divide the flow of each pixel by its own baseline.
%
%   flow is Y x X x T (all frames of its pixels). cutoffHz == 0 uses the
%   per-pixel temporal mean (NaN samples ignored); cutoffHz > 0 uses the
%   low-passed baseline of LOCALLOWPASSBASELINE. NaN samples stay NaN; for
%   the baseline only, they are interpolated.

szFlow = size(flow);
flow = double(flow);
if cutoffHz == 0
    flow = single(flow ./ mean(flow, 3, 'omitnan'));
    return
end

Nt = szFlow(3);
Z = reshape(flow, [], Nt).';                       % T x pixels
clear flow
if any(isnan(Z), 'all')
    Zfill = fillmissing(Z, 'linear', 1, 'EndValues', 'nearest');
    Zfill(~isfinite(Zfill)) = 0;      % pixels without two valid samples: no baseline (NaN output)
else
    Zfill = Z;
end
B = localLowpassBaseline(Zfill, cutoffHz, frameRateHz);
clear Zfill
B(B <= 0) = NaN;
flow = single(reshape((Z ./ B).', szFlow));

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

% Rare very large samples of 1/K^2 (a window with almost no variance) would
% raise the baseline for tens of seconds around them: for the baseline only,
% samples above 10 times the median flow of the pixel are clipped (the
% output keeps its own values).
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

function cutoffHz = localEffectiveBaselineCutoff(cutoffHz, nFrames, frameRateHz)
%LOCALEFFECTIVEBASELINECUTOFF Validate the baseline cutoff against the recording.
%
%   A recording shorter than 1.5 periods of the cutoff cannot support the
%   baseline, so the cutoff is raised to 1.5 / duration, with a warning.

assert(~isempty(which('filtfilt')), ...
    'Umitoolbox:run_BloodFlow:MissingSignalProcessingToolbox', ...
    ['A BaselineCutoffHz > 0 needs the Signal Processing Toolbox (filtfilt, ' ...
     'fdesign). Set BaselineCutoffHz to 0 to divide by the temporal mean.']);
assert(isfinite(frameRateHz) && frameRateHz > 0, ...
    'Umitoolbox:run_BloodFlow:MissingFrameRate', ...
    'A BaselineCutoffHz > 0 needs the frame rate of the input file header.');
assert(cutoffHz < frameRateHz / 2, ...
    'Umitoolbox:run_BloodFlow:InvalidCutoff', ...
    'BaselineCutoffHz (%g Hz) must be below the Nyquist frequency (%g Hz).', ...
    cutoffHz, frameRateHz / 2);

durationSec = double(nFrames) / double(frameRateHz);
if durationSec < 1.5 / cutoffHz
    raisedHz = 1.5 / durationSec;
    assert(raisedHz < frameRateHz / 2, ...
        'Umitoolbox:run_BloodFlow:InvalidCutoff', ...
        ['The recording (%d frames, %g s) is too short for a baseline ' ...
         'cutoff; set BaselineCutoffHz to 0.'], nFrames, durationSec);
    warning('Umitoolbox:run_BloodFlow:BaselineCutoffRaised', ...
        ['BaselineCutoffHz (%g Hz, a %g s period) is raised to %g Hz: the ' ...
         'recording (%d frames at %g Hz = %g s) is shorter than 1.5 periods, ' ...
         'so the cutoff is set to 1.5 / duration.'], ...
        cutoffHz, 1 / cutoffHz, raisedHz, nFrames, frameRateHz, durationSec);
    cutoffHz = raisedHz;
end

end

function exposureMsec = localResolveExposure(mdIn, exposureOpt, datFile)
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
    'Umitoolbox:run_BloodFlow:MissingExposure', ...
    ['Could not resolve a positive exposure time from the metadata of "%s". ' ...
     'Set the "ExposureMsec" parameter explicitly.'], datFile);

end

function datFile = localResolveDatFile(SaveFolder, fileName)
%LOCALRESOLVEDATFILE Resolve a .dat basename/filename against SaveFolder.

[~, ~, ext] = fileparts(fileName);
assert(isempty(ext) || strcmpi(ext, '.dat'), ...
    'Umitoolbox:run_BloodFlow:UnsupportedInputFile', ...
    'Unsupported input file extension "%s". Only .dat files are supported.', ext);
if isempty(ext)
    fileName = [fileName '.dat'];
end

datFile = fileName;
if ~isfile(datFile)
    datFile = fullfile(SaveFolder, fileName);
end

assert(isfile(datFile), ...
    'Umitoolbox:run_BloodFlow:FileNotFound', ...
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
