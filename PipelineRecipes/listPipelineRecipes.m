function recipes = listPipelineRecipes(mode, varargin)
%LISTPIPELINERECIPES The ready-made pipelines available for a mode.
%
%   recipes = listPipelineRecipes()
%   recipes = listPipelineRecipes(mode)
%
%   Reads recipes.json (written by buildPipelineRecipes) and returns the
%   recipes of MODE ('DataViewer' or 'Batch'; all when omitted) whose .pipe
%   file exists, in the order of the manifest. A struct array with fields
%       name, variant, mode, title, description - as in the manifest
%       file     - file name of the .pipe
%       path     - full path of the .pipe
%   It is empty when there is no manifest. A recipe whose file is missing is
%   left out, never an error.
%
%   See also: buildPipelineRecipes, pipelineRecipeDefinitions

recipes = struct('name', {}, 'variant', {}, 'mode', {}, 'title', {}, ...
    'description', {}, 'file', {}, 'path', {});
folder = fileparts(mfilename('fullpath'));
if nargin > 2 && strcmpi(char(string(varargin{1})), 'Folder')
    folder = char(string(varargin{2}));   % test seam: another recipe folder
end
manifestFile = fullfile(folder, 'recipes.json');
if ~isfile(manifestFile)
    return
end
try
    manifest = jsondecode(fileread(manifestFile));
catch
    return
end
for k = 1:numel(manifest)
    entry = manifest(k);
    if nargin > 0 && ~strcmpi(char(string(mode)), entry.mode)
        continue
    end
    filePath = fullfile(folder, entry.file);
    if ~isfile(filePath)
        continue
    end
    recipes(end+1) = struct('name', entry.name, 'variant', entry.variant, ...
        'mode', entry.mode, 'title', entry.title, 'description', entry.description, ...
        'file', entry.file, 'path', filePath); %#ok<AGROW>
end
end
