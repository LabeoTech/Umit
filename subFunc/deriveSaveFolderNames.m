function result = deriveSaveFolderNames(RawFolders, ParentFolder, options)
%DERIVESAVEFOLDERNAMES Propose one new SaveFolder per RawFolder, named after the RawFolder.
%
%   result = deriveSaveFolderNames(RawFolders, ParentFolder)
%   result = deriveSaveFolderNames(RawFolders, ParentFolder, Prefix=, Suffix=, ...
%       AddParentOnCollision=)
%
%   Used by the batch "Data Folders" dialog of PipelineManagerTool when the
%   user starts from RawFolders and asks for new SaveFolders. Each result is
%   fullfile(ParentFolder, [Prefix <RawFolder name> Suffix]). Nothing is
%   created or written here; the disk is only read, to say what already
%   exists (see createSaveFolders for the creation).
%
%   Inputs
%       RawFolders   - string array, cellstr or char vector of full paths.
%       ParentFolder - full path of the folder that will hold the new
%                      SaveFolders ("Create in"). It does not need to exist.
%
%   Name-Value
%       Prefix, Suffix        - text joined to the name exactly as given
%                               (no separator is added). Default "".
%       AddParentOnCollision  - when several rows would get the same name,
%                               every row of that group gets its parent
%                               folder name in front of the RawFolder name
%                               (<parent>_<name>), and one level further up
%                               (<grandparent>_<parent>_<name>) while names
%                               are still equal. Rows that do not collide are
%                               untouched. Default true.
%
%   Output RESULT is a table with one row per RawFolder, in the input order:
%       RawFolder  - the input path, trimmed, without a trailing separator.
%       SaveFolder - the proposed full path ("" when it cannot be built).
%       Name       - the proposed folder name.
%       Renamed    - true when the name got parent folder names added.
%       DiskState  - "new", "empty" or "hasData": what SaveFolder is on disk
%                    now ("" when there is no proposal).
%       Problem    - "" or one of: "RawFolder not set", "Create-in folder
%                    must be a full path", "Invalid prefix, suffix or name",
%                    "Duplicate name", "Same as RawFolder", "A file with this
%                    name exists".
%       Status     - text for the table: the Problem, or "Will be created",
%                    "Exists, empty" or "Exists, has data", with "; Renamed
%                    (name taken)" and "(new parent folder)" notes added.
%       Blocking   - true when Problem is not empty. "Exists, has data" is a
%                    warning only, never blocking.
%
%   Name comparison is case-insensitive, as on Windows. Invalid names follow
%   the Windows rules (reserved characters, trailing space or dot, device
%   names such as CON or NUL).
%
%   See also createSaveFolders, fullfile, fileparts.

arguments
    RawFolders
    ParentFolder
    options.Prefix (1,1) string = ""
    options.Suffix (1,1) string = ""
    options.AddParentOnCollision (1,1) logical = true
end

raw = iTextColumn(RawFolders, 'RawFolders');
parentText = iTextColumn(ParentFolder, 'ParentFolder');
if numel(parentText) ~= 1
    error('Umitoolbox:DeriveSaveFolderNames:BadInput', ...
        'ParentFolder must be a single folder path.');
end

nRows = numel(raw);
for iRow = 1:nRows
    raw(iRow) = iCleanFolder(raw(iRow));
end
parent = iCleanFolder(parentText);
parentOk = iIsAbsolute(parent);

usable = false(nRows, 1);
ancestors = cell(nRows, 1);
for iRow = 1:nRows
    ancestors{iRow} = iAncestorNames(raw(iRow));
    usable(iRow) = ~isempty(ancestors{iRow});
end

levels = zeros(nRows, 1);
names = iBuildNames(ancestors, levels, usable);

if options.AddParentOnCollision
    % Rows that share a plain name form one group; the whole group moves up one
    % level together, so its names keep the same shape (M01_<date>_Raw, not
    % M01_<date>_Raw next to <date>_Raw).
    group = zeros(nRows, 1);
    usableIndex = find(usable);
    if ~isempty(usableIndex)
        [~, ~, groupOfUsable] = unique(lower(names(usableIndex)));
        group(usableIndex) = groupOfUsable;
    end
    for iPass = 1:64
        duplicate = iDuplicates(names, usable);
        if ~any(duplicate)
            break
        end
        moving = usable & ismember(group, group(duplicate));
        advanced = false;
        for iRow = reshape(find(moving), 1, [])
            if levels(iRow) < numel(ancestors{iRow}) - 1
                levels(iRow) = levels(iRow) + 1;
                advanced = true;
            end
        end
        names = iBuildNames(ancestors, levels, usable);
        if ~advanced
            break
        end
    end
    % Rows that stay identical (the same RawFolder twice) keep their plain
    % name: a longer name would not make them unique.
    stillDuplicate = iDuplicates(names, usable);
    levels(stillDuplicate) = 0;
    names = iBuildNames(ancestors, levels, usable);
end

candidates = strings(nRows, 1);
candidates(usable) = options.Prefix + names(usable) + options.Suffix;
duplicate = iDuplicates(candidates, usable);

saveFolder = strings(nRows, 1);
diskState = strings(nRows, 1);
problem = strings(nRows, 1);
status = strings(nRows, 1);
renamed = levels > 0 & ~duplicate;
parentExists = parentOk && isfolder(char(parent));

for iRow = 1:nRows
    if ~usable(iRow)
        problem(iRow) = "RawFolder not set";
        candidates(iRow) = "";
    elseif ~parentOk
        problem(iRow) = "Create-in folder must be a full path";
    elseif iInvalidName(candidates(iRow))
        problem(iRow) = "Invalid prefix, suffix or name";
    else
        saveFolder(iRow) = string(fullfile(char(parent), char(candidates(iRow))));
        if duplicate(iRow)
            problem(iRow) = "Duplicate name";
        elseif strcmpi(saveFolder(iRow), raw(iRow))
            problem(iRow) = "Same as RawFolder";
        elseif isfile(char(saveFolder(iRow)))
            problem(iRow) = "A file with this name exists";
        else
            diskState(iRow) = iDiskState(saveFolder(iRow));
        end
    end

    if problem(iRow) ~= ""
        status(iRow) = problem(iRow);
        continue
    end
    switch diskState(iRow)
        case "new"
            status(iRow) = "Will be created";
            if ~parentExists
                status(iRow) = status(iRow) + " (new parent folder)";
            end
        case "empty"
            status(iRow) = "Exists, empty";
        otherwise
            status(iRow) = "Exists, has data";
    end
    if renamed(iRow)
        status(iRow) = status(iRow) + "; Renamed (name taken)";
    end
end

result = table(raw, saveFolder, candidates, renamed, diskState, problem, status, ...
    problem ~= "", 'VariableNames', {'RawFolder', 'SaveFolder', 'Name', ...
    'Renamed', 'DiskState', 'Problem', 'Status', 'Blocking'});
end

function text = iTextColumn(value, label)
%ITEXTCOLUMN Return value as a string column; error for anything else.
if ischar(value)
    if isempty(value)
        text = "";
    else
        text = string(value);
    end
elseif isstring(value) || iscellstr(value)
    text = string(value(:));
else
    error('Umitoolbox:DeriveSaveFolderNames:BadInput', ...
        '%s must be a string array, a cellstr or a char vector.', label);
end
text(ismissing(text)) = "";
text = reshape(text, [], 1);
end

function folder = iCleanFolder(folder)
%ICLEANFOLDER Trim, unify separators and drop trailing separators (keep a root).
original = strtrim(folder);
folder = original;
if filesep == '\'
    folder = replace(folder, "/", "\");
end
trimmed = regexprep(char(folder), '[\\/]+$', '');
if isempty(trimmed) && strlength(original) > 0
    trimmed = filesep;
end
folder = string(trimmed);
end

function tf = iIsAbsolute(folder)
%IISABSOLUTE True for a drive-letter path, a UNC path or a POSIX root path.
text = char(folder);
if ispc
    tf = ~isempty(regexp(text, '^[A-Za-z]:($|[\\/])', 'once')) ...
        || startsWith(text, '\\');
else
    tf = startsWith(text, '/');
end
end

function names = iAncestorNames(folder)
%IANCESTORNAMES Folder names from the leaf upwards: [leaf, parent, grandparent...].
names = strings(1, 0);
current = char(folder);
for iLevel = 1:64
    [up, stem, ext] = fileparts(current);
    leaf = [stem ext];
    if isempty(leaf)
        break
    end
    names(end+1) = string(leaf); %#ok<AGROW>
    if strcmp(up, current) || isempty(up)
        break
    end
    current = up;
end
end

function names = iBuildNames(ancestors, levels, usable)
%IBUILDNAMES Join the leaf and its first LEVELS ancestors, outermost first.
names = strings(numel(levels), 1);
for iRow = find(usable).'
    used = ancestors{iRow}(1:levels(iRow) + 1);
    names(iRow) = strjoin(flip(used), "_");
end
end

function mask = iDuplicates(names, usable)
%IDUPLICATES Rows whose name equals another usable row's name (case-insensitive).
mask = false(numel(names), 1);
index = find(usable);
if numel(index) < 2
    return
end
[~, ~, group] = unique(lower(names(index)));
counts = accumarray(group, 1);
mask(index) = counts(group) > 1;
end

function tf = iInvalidName(name)
%IINVALIDNAME True when name cannot be a Windows folder name.
text = char(name);
if isempty(text) || any(text < 32) || any(ismember(text, '<>:"/\|?*'))
    tf = true;
    return
end
if text(end) == ' ' || text(end) == '.'
    tf = true;
    return
end
base = upper(strtok(text, '.'));
reserved = ["CON", "PRN", "AUX", "NUL", "COM1", "COM2", "COM3", "COM4", ...
    "COM5", "COM6", "COM7", "COM8", "COM9", "LPT1", "LPT2", "LPT3", ...
    "LPT4", "LPT5", "LPT6", "LPT7", "LPT8", "LPT9"];
tf = any(strcmp(string(base), reserved));
end

function state = iDiskState(folder)
%IDISKSTATE "new", "empty" or "hasData" for a folder path.
if ~isfolder(char(folder))
    state = "new";
    return
end
listing = dir(char(folder));
listing = listing(~ismember({listing.name}, {'.', '..'}));
if isempty(listing)
    state = "empty";
else
    state = "hasData";
end
end
