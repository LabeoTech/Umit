function tf = isBlankIllumination(color)
%ISBLANKILLUMINATION True for the blank illumination slot of an OiS200 cycle.
%
%   tf = isBlankIllumination(color)
%
%   An advanced illumination cycle can contain a "blank" slot: the camera is
%   triggered (so the slot counts toward FrameRateHz and the CameraTrig
%   pulses of the analog recording) but no frame is saved to img_*.bin.
%   info.txt lists it like any other slot (IlluminationN: blank).
%
%   Input:
%       color - Color of one Illumination entry of info.txt (char vector or
%               string scalar), or a cell array / string array of them.
%
%   Output:
%       tf    - Logical, true where the entry is a blank slot. The test is
%               exact and case-insensitive; surrounding white space is
%               ignored. Anything that is not text is not blank. The size
%               follows the input (scalar for a single color).
%
%   See also: ImagesClassification, ReadInfoFile

if iscell(color)
    tf = cellfun(@isBlankIllumination, color);
    return
end
if isstring(color) && ~isscalar(color)
    tf = arrayfun(@isBlankIllumination, color);
    return
end
tf = (ischar(color) || (isstring(color) && isscalar(color))) ...
    && strcmpi(strtrim(char(color)), 'blank');
end
