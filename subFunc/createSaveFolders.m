function [report, rollback] = createSaveFolders(Folders)
%CREATESAVEFOLDERS Create the SaveFolders that do not exist yet, with an undo.
%
%   [report, rollback] = createSaveFolders(Folders)
%
%   Used when the batch "Data Folders" dialog of PipelineManagerTool is
%   applied: PipelineManager refuses a SaveFolder that does not exist, so
%   the folders proposed by deriveSaveFolderNames (or typed by the user) are
%   created just before the manager is built.
%
%   Folders is a string array, cellstr or char vector of FULL paths (a
%   relative path would be created under the current folder, so it is
%   refused). Folders that already exist are left untouched. Missing parent
%   folders are created too, one level at a time, and recorded.
%
%   Creation stops at the first folder that cannot be created (for example a
%   file with that name exists, or the drive is read-only); nothing after it
%   is attempted.
%
%   Output REPORT (scalar struct):
%       success  - true when every folder exists afterwards
%       created  - cellstr, the folders this call created, in creation order
%                  (parent folders first)
%       existing - cellstr, the requested folders that already existed
%       failed   - the folder that could not be created, '' when none
%       message  - the system message for the failure, '' when none
%
%   ROLLBACK is a function handle: [removed, kept] = rollback() removes what
%   this call created, deepest first, but only folders that are still EMPTY.
%   It never removes a folder that existed before the call and never
%   deletes files. KEPT lists created folders that were left because they
%   now hold something.
%
%   See also deriveSaveFolderNames, mkdir, rmdir.

folders = iTextList(Folders);
for iFolder = 1:numel(folders)
    if ~iIsAbsolute(folders{iFolder})
        error('Umitoolbox:CreateSaveFolders:NotAbsolute', ...
            'Folder must be a full path, got "%s".', folders{iFolder});
    end
end

created = cell(0, 1);
existing = cell(0, 1);
failed = '';
message = '';

for iFolder = 1:numel(folders)
    target = folders{iFolder};
    if isfolder(target)
        existing{end+1, 1} = target; %#ok<AGROW>
        continue
    end

    chain = iMissingChain(target);
    for iLevel = 1:numel(chain)
        level = chain{iLevel};
        if isfolder(level)
            continue
        end
        [ok, msg] = mkdir(level);
        if ~ok || ~isfolder(level)
            failed = level;
            message = msg;
            break
        end
        created{end+1, 1} = level; %#ok<AGROW>
    end
    if ~isempty(failed)
        break
    end
end

report = struct('success', isempty(failed), 'created', {created}, ...
    'existing', {existing}, 'failed', failed, 'message', message);
rollback = @() iRollback(created);
end

function chain = iMissingChain(target)
%IMISSINGCHAIN The folders to create for target, topmost missing one first.
chain = {target};
current = target;
for iLevel = 1:64
    up = fileparts(current);
    if isempty(up) || strcmp(up, current) || isfolder(up)
        break
    end
    chain = [{up}, chain]; %#ok<AGROW>
    current = up;
end
end

function [removed, kept] = iRollback(created)
%IROLLBACK Remove the created folders that are still empty, deepest first.
removed = cell(0, 1);
kept = cell(0, 1);
for iFolder = numel(created):-1:1
    folder = created{iFolder};
    if ~isfolder(folder)
        continue
    end
    listing = dir(folder);
    listing = listing(~ismember({listing.name}, {'.', '..'}));
    if isempty(listing) && rmdir(folder)
        removed{end+1, 1} = folder; %#ok<AGROW>
    else
        kept{end+1, 1} = folder; %#ok<AGROW>
    end
end
end

function folders = iTextList(value)
%ITEXTLIST Return value as a unique cellstr column of trimmed paths.
if ischar(value)
    value = {value};
elseif isstring(value) || iscellstr(value)
    value = cellstr(string(value(:)));
else
    error('Umitoolbox:CreateSaveFolders:BadInput', ...
        'Folders must be a string array, a cellstr or a char vector.');
end
folders = cellfun(@strtrim, value(:), 'UniformOutput', false);
if any(cellfun(@isempty, folders))
    error('Umitoolbox:CreateSaveFolders:BadInput', 'A folder path is empty.');
end
folders = cellfun(@(f) regexprep(f, '[\\/]+$', ''), folders, 'UniformOutput', false);
[~, keep] = unique(lower(string(folders)), 'stable');
folders = folders(keep);
end

function tf = iIsAbsolute(folder)
%IISABSOLUTE True for a drive-letter path, a UNC path or a POSIX root path.
if ispc
    tf = ~isempty(regexp(folder, '^[A-Za-z]:($|[\\/])', 'once')) ...
        || startsWith(folder, '\\');
else
    tf = startsWith(folder, '/');
end
end
