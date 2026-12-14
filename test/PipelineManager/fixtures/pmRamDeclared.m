function outData = pmRamDeclared(data, SaveFolder, varargin)
%PMRAMDECLARED Test fixture for the RAM-factor tests: declares ramFactor 5.
%
%   Used by TestPipelineManagerRamFactor. A function that declares a ramFactor is
%   sized with it instead of the global multiplier. Returns the
%   data plus 1.

if nargin == 1 && (ischar(data) || (isstring(data) && isscalar(data))) && ...
        strcmpi(strtrim(char(string(data))), 'pipelineInfo')
    outData = localPipelineInfo();
    return
end

if ischar(data) || (isstring(data) && isscalar(data))
    fileName = char(string(data));
    if ~isfile(fileName)
        fileName = fullfile(SaveFolder, fileName);
    end
    data = loadData(fileName);
end

outData = single(data) + 1;
end

function info = localPipelineInfo()
info = PipelineManager.createPipelineInfo(mfilename, ...
    'Test fixture: ramFactor 5, adds 1 to the data.', 'ramFactor', 5);
info = PipelineManager.addInput(info, ...
    'data', 'ImageTimeSeries', 'Input data.', ...
    'position', 1, 'callType', 'positional', ...
    'isData', true, 'supportsFile', true, 'dataMode', 'either');
info = PipelineManager.addInput(info, ...
    'SaveFolder', 'SaveFolder', 'Output folder.', ...
    'kind', 'input', 'position', 2, 'callType', 'positional', ...
    'isData', false);
info = PipelineManager.addOutput(info, ...
    'outData', 'ImageTimeSeries', 'data', ...
    'Input plus one.', [mfilename '.dat'], 1, 'isData', true);
end
