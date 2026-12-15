function recipes = pipelineRecipeDefinitions()
%PIPELINERECIPEDEFINITIONS The ready-made pipelines (recipes) shipped with umIT.
%
%   recipes = pipelineRecipeDefinitions()
%
%   Returns one struct per recipe file (a recipe has a DataViewer and a Batch
%   version, and where it applies a continuous and a by-event variant) with
%   fields:
%       name        - recipe name (what is measured), for example
%                     'IntrinsicDynamicActivity'
%       variant     - 'Continuous', 'ByEvent' or '' (no variant)
%       mode        - 'DataViewer' or 'Batch'
%       title       - menu and page title
%       description - one or two sentences for the menu tooltip
%       file        - file name of the .pipe, <name>_<variant>_<mode>.pipe
%       build       - function handle build(pm) that adds the steps to an
%                     empty PipelineManager whose Save Folder holds the
%                     placeholder source file
%       sourceFile  - placeholder source file name the recipe starts from
%
%   The .pipe files and recipes.json are generated from these definitions
%   by buildPipelineRecipes; never edit them by hand.
%
%   Batch versions start with the data import (ImagesClassification) and,
%   for the by-event variants, the event detection (getEvents). DataViewer
%   versions start at the first processing step: the data is already
%   imported and its events already exist.
%
%   See also: buildPipelineRecipes, listPipelineRecipes

modes = {'DataViewer', 'Batch'};
defs = { ...
    'IntrinsicDynamicActivity', 'Continuous', 'red.dat', @iIntrinsicContinuous, ...
        'IntrinsicDynamicActivity: HbO and HbR over time', ...
        'Relative changes of HbO and HbR concentration over the whole recording.'; ...
    'IntrinsicDynamicActivity', 'ByEvent', 'red.dat', @iIntrinsicByEvent, ...
        'IntrinsicDynamicActivity: HbO and HbR averaged by event', ...
        'HbO and HbR responses to the stimulations, one averaged image time series per condition.'; ...
    'FluoDynamicActivity', 'Continuous', 'fluo_475.dat', @iFluoContinuous, ...
        'FluoDynamicActivity: corrected fluorescence over time', ...
        'Fluorescence corrected for hemodynamics with the intrinsic channels, as relative change.'; ...
    'FluoDynamicActivity', 'ByEvent', 'fluo_475.dat', @iFluoByEvent, ...
        'FluoDynamicActivity: corrected fluorescence averaged by event', ...
        'Hemodynamically corrected fluorescence responses to the stimulations, averaged by condition.'; ...
    'SpeckleDynamicActivity', 'ByEvent', 'speckle.dat', @iSpeckleByEvent, ...
        'SpeckleDynamicActivity: blood flow averaged by event', ...
        'Relative blood flow responses to the stimulations, averaged by condition.'; ...
    'SpeckleStaticVesselMap', '', 'speckle.dat', @iSpeckleMap, ...
        'SpeckleStaticVesselMap: map of the blood vessels', ...
        'A static image of the blood vessels from the temporal speckle contrast.'};

recipes = struct('name', {}, 'variant', {}, 'mode', {}, 'title', {}, ...
    'description', {}, 'file', {}, 'build', {}, 'sourceFile', {});
for iDef = 1:size(defs, 1)
    for iMode = 1:numel(modes)
        name = defs{iDef, 1};
        variant = defs{iDef, 2};
        parts = {name};
        if ~isempty(variant)
            parts{end+1} = variant; %#ok<AGROW>
        end
        parts{end+1} = modes{iMode}; %#ok<AGROW>
        isBatch = strcmp(modes{iMode}, 'Batch');
        builder = defs{iDef, 4};
        recipes(end+1) = struct( ...
            'name', name, 'variant', variant, 'mode', modes{iMode}, ...
            'title', defs{iDef, 5}, 'description', defs{iDef, 6}, ...
            'file', [strjoin(parts, '_') '.pipe'], ...
            'build', @(pm) builder(pm, isBatch), ...
            'sourceFile', defs{iDef, 3}); %#ok<AGROW>
    end
end
end

% -------------------------------------------------------------------------
% Intrinsic: HbO and HbR
% -------------------------------------------------------------------------
function iIntrinsicContinuous(pm, isBatch)
if isBatch
    pm.addStep('ImagesClassification');
end
pm.addStep('HemoCompute', 'input', 'red.dat');
end

function iIntrinsicByEvent(pm, isBatch)
if isBatch
    pm.addStep('ImagesClassification');
    pm.addStep('getEvents');
end
hemo = pm.addStep('HemoCompute', 'input', 'red.dat');
iEventBranch(pm, [hemo ':HbO'], 'HbO_byEvent.dat', false);
iEventBranch(pm, [hemo ':HbR'], 'HbR_byEvent.dat', false);
end

% -------------------------------------------------------------------------
% Fluorescence corrected with the intrinsic channels
% -------------------------------------------------------------------------
function iFluoContinuous(pm, isBatch)
if isBatch
    pm.addStep('ImagesClassification');
end
corr = pm.addStep('HemoCorrection', 'input', 'fluo_475.dat');
% Relative change with a slow baseline and a 3 Hz low-pass signal. The high
% cut-off must stay below half the frame rate of the recording: the docs and
% the chart tell the user to adapt it.
norm = pm.addStep('normalizeLPF', 'input', [corr ':outData'], 'saveas', 'FluoRelativeChange.dat');
pm.setParameterValue(norm, 'SignalCutoffHz', 3);
end

function iFluoByEvent(pm, isBatch)
if isBatch
    pm.addStep('ImagesClassification');
    pm.addStep('getEvents');
end
corr = pm.addStep('HemoCorrection', 'input', 'fluo_475.dat');
iEventBranch(pm, [corr ':outData'], 'Fluo_byEvent.dat', true);
end

% -------------------------------------------------------------------------
% Speckle
% -------------------------------------------------------------------------
function iSpeckleByEvent(pm, isBatch)
if isBatch
    pm.addStep('ImagesClassification');
    pm.addStep('getEvents');
end
flow = pm.addStep('Ana_Speckle', 'input', 'speckle.dat');
pm.setParameterValue(flow, 'bNormalize', true);
iEventBranch(pm, [flow ':outData'], 'Flow_byEvent.dat', false);
end

function iSpeckleMap(pm, isBatch)
if isBatch
    pm.addStep('ImagesClassification');
end
map = pm.addStep('SpeckleMapping', 'input', 'speckle.dat');
pm.setParameterValue(map, 'sType', 'Temporal');
end

% -------------------------------------------------------------------------
% Shared: split the continuous data by event, optionally normalize each trial
% to its pre-stimulus baseline, then average the trials of each condition.
% -------------------------------------------------------------------------
function iEventBranch(pm, sourceRef, finalName, normalizeTrials)
split = pm.addStep('split_data_by_event', 'input', sourceRef);
last = [split ':outData'];
if normalizeTrials
    norm = pm.addStep('normalizeBSLN', 'input', last);
    pm.setParameterValue(norm, 'normalizationMode', 'trial');
    last = [norm ':outData'];
end
agg = pm.addStep('apply_aggregate_function', 'input', last, 'saveas', finalName);
pm.setParameterValue(agg, 'dimensionName', 'E');
pm.setParameterValue(agg, 'aggregateFcn', 'mean');
end
