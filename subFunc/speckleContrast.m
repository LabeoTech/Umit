function K = speckleContrast(I, meanI, sType, kernelSize)
%SPECKLECONTRAST Speckle contrast K = std / mean over the same window.
%
%   K = speckleContrast(I, meanI, sType, kernelSize)
%
%   Shared by RUN_BLOODFLOW and SPECKLEMAPPING so that both use the same
%   definition of K.
%
%   Inputs:
%       I          - Y x X x T intensity (double).
%       meanI      - Y x X mean of every pixel over the whole recording
%                    (double; NaN samples ignored).
%       sType      - 'spatial' or 'temporal'.
%       kernelSize - Odd integer >= 3: disk of diameter kernelSize
%                    (fspecial('disk', (kernelSize-1)/2) > 0) for 'spatial',
%                    number of consecutive frames for 'temporal'.
%
%   Output:
%       K          - Y x X x T speckle contrast (double), same size as I.
%
%   Definition (std and mean over the SAME window, symmetric padding at the
%   borders, N-1 normalization):
%       'spatial'  - with n = I ./ meanI - 1 (the static spatial structure,
%                    such as fixed pattern, static speckle and illumination
%                    gradient, is removed by the division by the recording
%                    mean), frame by frame:
%                        K = std_w(n) / (1 + mean_w(n))
%       'temporal' - for each pixel, over kernelSize consecutive frames:
%                        K = std_t(I) / mean_t(I)
%
%   Because the denominator is local, K does not follow a slow change of the
%   illumination (for example the laser warming up). A window whose mean is
%   <= 0 gives NaN. A variance that cannot be told from rounding error (a
%   constant window, for example dead or saturated pixels) gives K = 0.
%   NaN samples make every window that contains them NaN.
%
%   Numerical notes:
%       The values are centered on 0 before the local std is taken, to avoid
%       cancellation when K is small. The spatial window moments come from two
%       IMFILTER calls (the numbers of STDFILT plus a window mean, in one
%       filtering); the temporal ones from MOVSTD and MOVMEAN.
%
%   See also RUN_BLOODFLOW, SPECKLEMAPPING, IMFILTER, MOVSTD.

switch sType
    case 'spatial'
        n = I ./ meanI - 1;
        nhood = fspecial('disk', (kernelSize - 1) / 2) > 0;
        nPx = nnz(nhood);
        w = nhood / nPx;
        M1 = imfilter(n, w, 'symmetric');
        M2 = imfilter(n .^ 2, w, 'symmetric');
        V = (M2 - M1 .^ 2) * (nPx / (nPx - 1));
        V(V <= 16 * eps(M2)) = 0;
        M = 1 + M1;
        M(M <= 0) = NaN;
        K = sqrt(V) ./ M;
    case 'temporal'
        halfWidth = (kernelSize - 1) / 2;
        Ip = padarray(I - meanI, [0 0 halfWidth], 'symmetric');
        S = movstd(Ip, kernelSize, 0, 3, 'Endpoints', 'discard');
        M = meanI + movmean(Ip, kernelSize, 3, 'Endpoints', 'discard');
        M(M <= 0) = NaN;
        K = S ./ M;
        K(K < 1e-12) = 0;
    otherwise
        error('Umitoolbox:speckleContrast:InvalidSType', ...
            'sType must be "spatial" or "temporal".');
end

end
