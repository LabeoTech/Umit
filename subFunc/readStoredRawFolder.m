function info = readStoredRawFolder(SaveFolder)
%READSTOREDRAWFOLDER Read the RawFolder a SaveFolder remembers, without failing.
%
%   info = readStoredRawFolder(SaveFolder)
%
%   Used by the batch "Data Folders" dialog of PipelineManagerTool to prefill
%   the RawFolder of a SaveFolder that already holds results. The value is
%   read from DataParams.folders.RawFolder in SaveFolder/DataParams.mat (the
%   older DataParams.RawFolder / DataParams.rawFolder fields are read too).
%   Only DataParams.mat is read; nothing is written and the rest of the file
%   is not validated, so an unrelated problem in it does not hide the path.
%
%   Output INFO (scalar struct):
%       path    - string. The stored RawFolder when state is "found",
%                 otherwise "Missing" (the value the dialog uses for an
%                 unlinked RawFolder).
%       stored  - string. What the file holds ("" when nothing is stored).
%       state   - "found"      a stored RawFolder that exists on disk
%                 "notFound"   a stored RawFolder that is not a folder on
%                              disk (moved, deleted, on another machine) or
%                              is not a full path
%                 "none"       no usable record: SaveFolder is not a folder,
%                              there is no DataParams.mat, or no RawFolder
%                              is stored (empty or "Missing")
%                 "unreadable" DataParams.mat could not be read
%       message - "" or a short reason for notFound / unreadable.
%
%   This function never throws for a bad SaveFolder or a bad file.
%
%   See also loadDataParams, createDataParams.

info = struct('path', "Missing", 'stored', "", 'state', "none", 'message', "");

if ~(ischar(SaveFolder) || (isstring(SaveFolder) && isscalar(SaveFolder)))
    return
end
folder = strtrim(char(string(SaveFolder)));
if isempty(folder) || ~isfolder(folder)
    return
end

filePath = fullfile(folder, 'DataParams.mat');
if ~isfile(filePath)
    return
end

try
    S = load(filePath, 'DataParams');
catch loadError
    info.state = "unreadable";
    info.message = "DataParams.mat could not be read: " + string(loadError.message);
    return
end

if ~isfield(S, 'DataParams') || ~isstruct(S.DataParams) || ~isscalar(S.DataParams)
    info.state = "unreadable";
    info.message = "DataParams.mat has no DataParams structure";
    return
end

stored = iStoredText(S.DataParams);
if stored == "" || strcmpi(stored, "Missing")
    return
end

info.stored = stored;
if ~iIsFullPath(stored)
    info.state = "notFound";
    info.message = "The stored RawFolder is not a full path";
elseif ~isfolder(char(stored))
    info.state = "notFound";
    info.message = "The stored RawFolder is not on disk";
else
    info.state = "found";
    info.path = stored;
end
end

function text = iStoredText(DataParams)
%ISTOREDTEXT RawFolder text from the current field, else the legacy fields.
text = "";
if isfield(DataParams, 'folders') && isstruct(DataParams.folders) && ...
        isscalar(DataParams.folders) && isfield(DataParams.folders, 'RawFolder')
    text = iAsText(DataParams.folders.RawFolder);
end
if text ~= ""
    return
end
legacyNames = {'RawFolder', 'rawFolder'};
for iName = 1:numel(legacyNames)
    if isfield(DataParams, legacyNames{iName})
        text = iAsText(DataParams.(legacyNames{iName}));
        if text ~= ""
            return
        end
    end
end
end

function text = iAsText(value)
%IASTEXT A trimmed string for a text scalar, "" for anything else.
text = "";
if ischar(value) && (isrow(value) || isempty(value))
    text = strtrim(string(value));
elseif isstring(value) && isscalar(value) && ~ismissing(value)
    text = strtrim(value);
end
end

function tf = iIsFullPath(text)
%IISFULLPATH True for a drive or UNC path (Windows) or a rooted path.
text = char(text);
if ispc
    tf = ~isempty(regexp(text, '^[A-Za-z]:[\\/]', 'once')) || startsWith(text, '\\');
else
    tf = startsWith(text, '/');
end
end
