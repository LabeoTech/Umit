function outData = pmRamNeedsRam(data, SaveFolder, varargin)
%PMRAMNEEDSRAM Test fixture for the RAM-factor tests: accepts only an in-RAM array, ramFactor 6.
%
%   Used by TestPipelineManagerRamFactor. A function whose input cannot be a file is
%   always loaded into RAM, so it matters to the lookahead of earlier steps. Returns the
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
    'Test fixture: RAM-only input, ramFactor 6, adds 1 to the data.', 'ramFactor', 6);
info = PipelineManager.addInput(info, ...
    'data', 'ImageTimeSeries', 'Input data.', ...
    'position', 1, 'callType', 'positional', ...
    'isData', true, 'supportsFile', false, 'dataMode', 'either');
info = PipelineManager.addInput(info, ...
    'SaveFolder', 'SaveFolder', 'Output folder.', ...
    'kind', 'input', 'position', 2, 'callType', 'positional', ...
    'isData', false);
info = PipelineManager.addOutput(info, ...
    'outData', 'ImageTimeSeries', 'data', ...
    'Input plus one.', [mfilename '.dat'], 1, 'isData', true);
end
