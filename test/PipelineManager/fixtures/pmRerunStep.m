function outData = pmRerunStep(data, SaveFolder, varargin)
%PMRERUNSTEP Test fixture for the re-run tests: fails when SaveFolder holds FAIL.flag, else returns data + 1.
%
%   Used by TestPipelineManagerRerunFailed. Each real execution increments the
%   counter getappdata(0, 'pmRerunLog').pmRerunStep.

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

if isfile(fullfile(SaveFolder, "FAIL.flag"))
    error("pmRerunStep:Forced", "Forced failure for the re-run test.");
end

key = mfilename;
callLog = getappdata(0, 'pmRerunLog');
if isempty(callLog)
    callLog = struct();
end
if isfield(callLog, key)
    callLog.(key) = callLog.(key) + 1;
else
    callLog.(key) = 1;
end
setappdata(0, 'pmRerunLog', callLog);

outData = single(data) + 1;
end

function info = localPipelineInfo()
info = PipelineManager.createPipelineInfo(mfilename, ...
    'Test fixture: counts its calls and adds 1 to the data.');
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
