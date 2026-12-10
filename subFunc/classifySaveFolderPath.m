function info = classifySaveFolderPath(Folder)
%CLASSIFYSAVEFOLDERPATH Say what a typed or derived SaveFolder path is, without writing.
%
%   info = classifySaveFolderPath(Folder)
%
%   Used by the batch "Data Folders" dialog of PipelineManagerTool to give a
%   status to a SaveFolder that may not exist yet (typed in the table, or
%   proposed by deriveSaveFolderNames). The disk is only read.
%
%   Output INFO (scalar struct):
%       state   - "new"     a valid full path that does not exist (it can be
%                           created, parents included)
%                 "empty"   an existing folder with nothing in it
%                 "hasData" an existing folder that holds files or folders
%                 "file"    a file exists with this path
%                 "invalid" not usable, see problem
%       problem - "" or the reason: "SaveFolder is empty", "SaveFolder must
%                 be a full path", "Invalid folder name: <name>".
%
%   A name is invalid by the Windows rules (reserved characters, a trailing
%   space or dot, device names such as CON or NUL), the same rule as
%   deriveSaveFolderNames, so a path is accepted here only if it could also
%   be created.
%
%   See also deriveSaveFolderNames, createSaveFolders.

% Not trimmed: a trailing space is part of the name and makes it invalid, as on
% Windows. The caller trims what the user typed.
text = regexprep(char(string(Folder)), '[\\/]+$', '');
info = struct('state', "invalid", 'problem', "");

if isempty(text)
    info.problem = "SaveFolder is empty";
    return
end

if ispc
    isDrive = ~isempty(regexp(text, '^[A-Za-z]:($|[\\/])', 'once'));
    isUnc = startsWith(text, '\\');
    if ~isDrive && ~isUnc
        info.problem = "SaveFolder must be a full path";
        return
    end
    if isUnc
        rest = regexprep(text, '^\\\\[^\\/]+[\\/]+[^\\/]+', '');
    else
        rest = regexprep(text, '^[A-Za-z]:', '');
    end
else
    if ~startsWith(text, '/')
        info.problem = "SaveFolder must be a full path";
        return
    end
    rest = text;
end

parts = strsplit(rest, {'\', '/'});
parts = parts(~cellfun(@isempty, parts));
for iPart = 1:numel(parts)
    if iInvalidName(parts{iPart})
        info.problem = "Invalid folder name: " + string(parts{iPart});
        return
    end
end

if isfolder(text)
    listing = dir(text);
    listing = listing(~ismember({listing.name}, {'.', '..'}));
    if isempty(listing)
        info.state = "empty";
    else
        info.state = "hasData";
    end
elseif isfile(text)
    info.state = "file";
else
    info.state = "new";
end
end

function tf = iInvalidName(name)
%IINVALIDNAME True when name cannot be a Windows folder name.
if any(name < 32) || any(ismember(name, '<>:"/\|?*'))
    tf = true;
    return
end
if name(end) == ' ' || name(end) == '.'
    tf = true;
    return
end
base = upper(strtok(name, '.'));
reserved = ["CON", "PRN", "AUX", "NUL", "COM1", "COM2", "COM3", "COM4", ...
    "COM5", "COM6", "COM7", "COM8", "COM9", "LPT1", "LPT2", "LPT3", ...
    "LPT4", "LPT5", "LPT6", "LPT7", "LPT8", "LPT9"];
tf = any(strcmp(string(base), reserved));
end
