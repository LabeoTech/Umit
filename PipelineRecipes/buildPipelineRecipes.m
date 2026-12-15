function report = buildPipelineRecipes(varargin)
%BUILDPIPELINERECIPES Generate the recipe .pipe files and recipes.json.
%
%   report = buildPipelineRecipes()
%   report = buildPipelineRecipes('OutputFolder', folder)
%
%   Builds every recipe of pipelineRecipeDefinitions in a temporary Save
%   Folder that holds small placeholder source files, saves it as a .pipe in
%   OutputFolder (default: this folder, PipelineRecipes) and writes
%   recipes.json, the manifest read by listPipelineRecipes. Run it after
%   changing a definition or after a change of a function a recipe uses; the
%   tests rebuild every recipe and check it loads and passes the preflight.
%
%   report is a struct array with fields file and steps (the step tags).
%
%   See also: pipelineRecipeDefinitions, listPipelineRecipes

p = inputParser;
addParameter(p, 'OutputFolder', fileparts(mfilename('fullpath')), @(x) ischar(x) || isstring(x));
parse(p, varargin{:});
outputFolder = char(string(p.Results.OutputFolder));
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end

projectRoot = fileparts(fileparts(mfilename('fullpath'))); %#ok<NASGU> used in the evalc below
recipes = pipelineRecipeDefinitions();
report = struct('file', {}, 'steps', {});
manifest = struct('name', {}, 'variant', {}, 'mode', {}, 'title', {}, ...
    'description', {}, 'file', {});

for k = 1:numel(recipes)
    r = recipes(k);
    workFolder = fullfile(tempname, 'SaveFolder');
    mkdir(workFolder);
    cleanup = onCleanup(@() iRemove(fileparts(workFolder)));
    iWritePlaceholderSource(workFolder, r.sourceFile);

    % The placeholder folder has no rig or events, so the manager prints
    % validation messages while the recipe is built: they are expected.
    evalc('pm = PipelineManager(workFolder, '''', projectRoot);');
    evalc('r.build(pm);');
    evalc('pm.savePipe(fullfile(outputFolder, r.file));');

    report(end+1) = struct('file', r.file, ...
        'steps', {{pm.nodes(strcmpi({pm.nodes.kind}, 'stream')).name}}); %#ok<AGROW>
    manifest(end+1) = struct('name', r.name, 'variant', r.variant, ...
        'mode', r.mode, 'title', r.title, 'description', r.description, ...
        'file', r.file); %#ok<AGROW>
    clear cleanup
end

fid = fopen(fullfile(outputFolder, 'recipes.json'), 'w');
fwrite(fid, jsonencode(manifest, 'PrettyPrint', true));
fclose(fid);
end

function iWritePlaceholderSource(folder, fileName)
%IWRITEPLACEHOLDERSOURCE A tiny non-square Y-X-T .dat with a frame rate.
AcqInfoStream = struct('Width', 3, 'Height', 2, 'Length', 4, ...
    'FrameRateHz', 10, 'ExposureMsec', 1);
AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, ...
    struct('DatFile', fileName, 'Length', 4, 'FrameRateHz', 10));
save(fullfile(folder, 'AcqInfos.mat'), 'AcqInfoStream');
saveData(fullfile(folder, fileName), single(reshape(1:24, [2 3 4])), ...
    'DimNames', {'Y', 'X', 'T'}, 'Info', struct('frameRateHz', 10, 'exposureMsec', 5));
end

function iRemove(folder)
if isfolder(folder)
    rmdir(folder, 's');
end
end
