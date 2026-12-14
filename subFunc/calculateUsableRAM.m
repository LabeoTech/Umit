function [usableBytes, availBytes, totalBytes] = calculateUsableRAM(reserveFraction, maxUsableFraction)
%CALCULATEUSABLERAM RAM an operation may use right now, without paging.
%
%   [usableBytes, availBytes, totalBytes] = calculateUsableRAM()
%   [usableBytes, availBytes, totalBytes] = calculateUsableRAM(reserveFraction)
%   [usableBytes, availBytes, totalBytes] = calculateUsableRAM( ...
%       reserveFraction, maxUsableFraction)
%
%   The single definition of "usable RAM" shared by the chunk planner
%   (calculateMaxChunkSize) and the DataViewer cache (DatImageSource):
%
%       usableBytes = min(availBytes, maxUsableFraction * totalBytes) ...
%                     - reserveFraction * totalBytes
%
%   Available and total physical RAM come from queryRAM, the only place that
%   reads them.
%
%   Inputs:
%       reserveFraction   - Fraction of total physical RAM reserved for the
%                           operating system, MATLAB internals, fragmentation
%                           and unrelated allocations, in [0, 1). Default 0.2.
%       maxUsableFraction - Cap on the share of total physical RAM an operation
%                           may assume, in (0, 1]. Default 0.7.
%
%   Outputs:
%       usableBytes - Usable RAM in bytes. It is zero or negative when the
%                     reserve leaves nothing, and [] when RAM cannot be
%                     measured; the caller decides what to do in both cases.
%       availBytes, totalBytes - As returned by queryRAM ([] when unmeasured).
%
%   See also queryRAM, calculateMaxChunkSize.

arguments
    reserveFraction (1,1) double {mustBeGreaterThanOrEqual(reserveFraction, 0), ...
        mustBeLessThan(reserveFraction, 1)} = 0.2
    maxUsableFraction (1,1) double {mustBePositive, ...
        mustBeLessThanOrEqual(maxUsableFraction, 1)} = 0.7
end

[availBytes, totalBytes] = queryRAM();

if isempty(availBytes) || isempty(totalBytes) || ...
        ~isfinite(availBytes) || ~isfinite(totalBytes) || totalBytes <= 0
    usableBytes = [];
    return
end

usableBytes = min(double(availBytes), double(totalBytes) * maxUsableFraction) ...
    - double(totalBytes) * reserveFraction;
end
