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
%   See also RUN_SPECKLECONTRAST (the same K as a time series, same engine),
%   SPECKLECONTRAST (the K computation, shared with SPECKLEMAPPING),
%   SPECKLEMAPPING, RUN_ANA_SPECKLE, NORMALIZELPF.

% The computation, the parameters and the pipelineInfo are shared with
% RUN_SPECKLECONTRAST through private/speckleSeries.m.
spec = struct( ...
    'caller', mfilename, ...
    'quantity', 'Flow', ...
    'outputName', 'BloodFlow.dat', ...
    'version', '3.0.0', ...
    'description', 'Estimate time-resolved blood flow (1/(T*K^2)) from speckle contrast.');

% pipelineInfo query
if nargin == 1 && (ischar(SaveFolder) || (isstring(SaveFolder) && isscalar(SaveFolder))) ...
        && strcmpi(strtrim(char(string(SaveFolder))), 'pipelineInfo')
    outData = speckleSeries('info', spec);
    return
end

outData = speckleSeries('run', spec, SaveFolder, data, varargin{:});

end
