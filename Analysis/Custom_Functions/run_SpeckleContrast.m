function outData = run_SpeckleContrast(SaveFolder, data, varargin)
%RUN_SPECKLECONTRAST Compute the time-resolved speckle contrast K of raw speckle data.
%
%   outData = run_SpeckleContrast(SaveFolder, data)
%   outData = run_SpeckleContrast(SaveFolder, data, 'Name', Value, ...)
%   info    = run_SpeckleContrast('pipelineInfo')
%
%   This function computes the Laser Speckle Contrast Image (LSCI) frame by
%   frame, without averaging the contrast over time, and writes the speckle
%   contrast K itself. The input Y-X-T shape is preserved. It is the same K
%   that RUN_BLOODFLOW converts to flow with 1/(T*K^2) (both functions use
%   one private engine), so K does not depend on the exposure time and no
%   exposure metadata are needed.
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
%       2) Pixels with K <= 0 (for example a constant window: dead or
%          saturated pixels) or a non-finite K are set to NaN.
%       3) Optional (bNormalize): the K of each pixel is divided by its own
%          baseline, which gives relative contrast around 1 (the variations
%          of contrast of the pixel):
%            BaselineCutoffHz = 0 - the per-pixel temporal mean of the whole
%                                   recording (NaN samples ignored);
%            BaselineCutoffHz > 0 - a slow baseline that follows drifts
%                                   (4th-order Butterworth low-pass, zero
%                                   phase, as NORMALIZELPF). It is computed
%                                   on a block-averaged copy of the time
%                                   course (about 1 Hz, or 50 times the
%                                   cutoff if higher) and interpolated back.
%
%   Baseline notes (identical to RUN_BLOODFLOW):
%       - Only for the baseline, samples above 10 times the median K of the
%         pixel are clipped (for K this only acts on windows with a
%         near-zero positive mean); the output itself is not clipped.
%       - The ends of the recording are extended by an odd reflection of one
%         period about the mean of the first (last) 5% of a period. Expect
%         a per-pixel baseline error of a few percent over the first and
%         last 30 s.
%       - The baseline removes every change slower than about
%         1/BaselineCutoffHz. At 1/120 Hz a 2 s response is kept, a 10 s
%         response is kept at about 85%, a 30 s response at about 50% and a
%         60 s response at about 25%. Use 0 for slow-response analyses.
%       - Relative K is K / baseline(K). It is not the square root of the
%         relative flow of RUN_BLOODFLOW (flow is proportional to 1/K^2,
%         and the baseline of 1/K^2 is not 1/baseline(K)^2).
%       - A recording shorter than 1.5 periods (180 s at 1/120 Hz) cannot
%         support the baseline: the cutoff is raised to 1.5 / duration with
%         a warning (Umitoolbox:run_SpeckleContrast:BaselineCutoffRaised).
%       - A cutoff above the Nyquist frequency is an error
%         (Umitoolbox:run_SpeckleContrast:InvalidCutoff). A cutoff > 0 needs
%         the Signal Processing Toolbox (FILTFILT, FDESIGN).
%
%   Numerical notes:
%       K is computed in double precision on the intensity centered on 0
%       (the std is unchanged by the shift), because the normalized
%       intensity is close to 1 while K can be as small as 1e-5. A variance
%       that cannot be told from rounding error is treated as 0 (NaN K).
%       The output is single.
%
%   Inputs:
%       SaveFolder - Folder of the speckle file and of the .dat output.
%       data       - Name of a Y-X-T speckle .dat file (looked up in
%                    SaveFolder, or used as-is when it is a full path).
%                    The file is processed in chunks. Arrays and other
%                    layouts are not supported.
%
%   Name-Value parameters:
%       sType           - Speckle contrast mode.
%                         Allowed: 'Spatial', 'Temporal'
%                         Default: 'Temporal'
%       KernelSize      - Size of the contrast window: a disk inscribed in
%                         a KernelSize x KernelSize square, i.e.
%                         fspecial('disk', (KernelSize-1)/2) > 0
%                         ('Spatial'), or KernelSize frames ('Temporal').
%                         Odd integer >= 3 (an odd window is required; a
%                         size of 1 gives K = 0).
%                         Default: 5
%       bNormalize      - Logical scalar. If true, divide the K of each
%                         pixel by its own baseline (output becomes relative
%                         contrast, unitless); see BaselineCutoffHz.
%                         Default: false
%       BaselineCutoffHz - Cutoff (Hz) of the low-pass baseline used by
%                         bNormalize. 0 divides by the per-pixel temporal
%                         mean of the whole recording. Ignored when
%                         bNormalize is false. Raised, with a warning, for
%                         recordings shorter than 1.5 periods.
%                         Default: 1/120 (0.0083 Hz)
%
%   Output:
%       outData    - Full path to the Y-X-T SpeckleContrast.dat output in
%                    SaveFolder (single precision, same axes and rate as the
%                    input).
%
%   See also RUN_BLOODFLOW (flow from the same K), SPECKLECONTRAST (the K
%   computation, shared with SPECKLEMAPPING), SPECKLEMAPPING (time-averaged
%   K map), NORMALIZELPF.

% The computation, the parameters and the pipelineInfo are shared with
% RUN_BLOODFLOW through private/speckleSeries.m.
spec = struct( ...
    'caller', mfilename, ...
    'quantity', 'K', ...
    'outputName', 'SpeckleContrast.dat', ...
    'version', '1.0.0', ...
    'description', 'Compute the time-resolved speckle contrast K (std / mean) from speckle data.');

% pipelineInfo query
if nargin == 1 && (ischar(SaveFolder) || (isstring(SaveFolder) && isscalar(SaveFolder))) ...
        && strcmpi(strtrim(char(string(SaveFolder))), 'pipelineInfo')
    outData = speckleSeries('info', spec);
    return
end

outData = speckleSeries('run', spec, SaveFolder, data, varargin{:});

end
