function outFile = pmPreflightInitializer(RawFolder, SaveFolder, varargin)
%PMPREFLIGHTINITIALIZER Test fixture: initializer whose channels depend on its RawFolder.
%
%   Mimics ImagesClassification for the preflight tests of PipelineManager.
%   It always produces alpha.dat and, only when RawFolder holds the marker
%   file beta.flag, also beta.dat. Its manifest output declares both names.
%
%   pmPreflightInitializer('preflight', SaveFolder, parameters, context)
%   - appends the context it received to getappdata(0, 'pmPreflightLog');
%   - errors (pmPreflightInitializer:ChannelNotProduced) when
%     context.ExpectedFiles holds a .dat file the folder will not produce;
%   - returns outcome.warnings with one entry when RawFolder holds the
%     marker file warn.flag.

if nargin == 1 && strcmpi(char(string(RawFolder)), 'pipelineInfo')
    outFile = PipelineManager.createPipelineInfo(mfilename, ...
        'Write alpha.dat and, if the raw folder says so, beta.dat.');
    outFile.freshSaveFolderRole = 'acquisition-initializer';
    outFile.supportsPreflight = true;
    outFile = PipelineManager.addInput(outFile, 'RawFolder', 'RawFolder', ...
        'Fixture raw folder.', 'kind', 'input', 'position', 1, ...
        'callType', 'positional', 'isData', false);
    outFile = PipelineManager.addInput(outFile, 'SaveFolder', 'SaveFolder', ...
        'Fixture output folder.', 'kind', 'input', 'position', 2, ...
        'callType', 'positional', 'isData', false);
    outFile = PipelineManager.addOutput(outFile, 'outFile', ...
        'ImageTimeSeries', 'file', 'Fixture data files.', ...
        {'alpha.dat', 'beta.dat'}, 1, 'isData', true, 'saveFileName', '');
    return
end

if strcmpi(char(string(RawFolder)), 'preflight')
    outFile = localPreflight(varargin{2});
    return
end

assert(isfolder(RawFolder));
assert(isfolder(SaveFolder));

produced = localProduced(RawFolder);
AcqInfoStream = struct( ...
    'Width', 1, ...
    'Height', 1, ...
    'Length', 1, ...
    'FrameRateHz', 1, ...
    'ExposureMsec', 1);
for k = 1:numel(produced)
    writeTestDat(fullfile(SaveFolder, produced{k}), single(1), 1, 1);
    AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, struct( ...
        'DatFile', produced{k}, 'Length', 1, 'FrameRateHz', 1));
end
save(fullfile(SaveFolder, 'AcqInfos.mat'), 'AcqInfoStream', '-mat');
outFile = produced;
end

function produced = localProduced(rawFolder)
produced = {'alpha.dat'};
if isfile(fullfile(rawFolder, 'beta.flag'))
    produced{end+1} = 'beta.dat';
end
end

function outcome = localPreflight(context)
entries = getappdata(0, 'pmPreflightLog');
if isempty(entries)
    entries = {};
end
entries{end+1} = context;
setappdata(0, 'pmPreflightLog', entries);

outcome = struct('warnings', {{}});
rawFolder = char(string(context.RawFolder));
if strcmpi(rawFolder, 'Missing')
    return
end
produced = localProduced(rawFolder);
outcome.producedFiles = produced;
for k = 1:numel(context.ExpectedFiles)
    file = context.ExpectedFiles(k).file;
    if endsWith(file, '.dat') && ~any(strcmp(file, produced))
        error('pmPreflightInitializer:ChannelNotProduced', ...
            '%s is not produced here (%s).', file, strjoin(produced, ', '));
    end
end
if isfile(fullfile(rawFolder, 'warn.flag'))
    outcome.warnings{end+1} = 'fixture warning';
end
end
