classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineRecipes < matlab.unittest.TestCase
    %TESTPIPELINERECIPES The ready-made pipelines (PipelineRecipes) are complete, current and valid.
    %
    %   A recipe has a DataViewer and a Batch version (and where it applies a
    %   continuous and a by-event variant). The .pipe files are generated from
    %   pipelineRecipeDefinitions; the tests check that the shipped files are
    %   the ones the definitions build, that they load and pass the checks of
    %   the pipeline manager on matching data, and that the list read by the
    %   menu follows the mode.
    %
    %   Data is 2 x 3 x 4 (Y, X, T): non-square.

    properties
        ProjectRoot char
        DataFolder char
    end

    methods (TestClassSetup)
        function resolveProjectRoot(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
        end
    end

    methods (TestMethodSetup)
        function createDataFolder(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.DataFolder = fullfile(fixture.Folder, 'SaveFolder');
            mkdir(testCase.DataFolder);
            for name = {'red.dat', 'green.dat', 'yellow.dat', 'fluo_475.dat', 'speckle.dat'}
                saveData(fullfile(testCase.DataFolder, name{1}), single(reshape(1:24, [2 3 4])), ...
                    'DimNames', {'Y', 'X', 'T'}, ...
                    'Info', struct('frameRateHz', 10, 'exposureMsec', 5));
            end
        end
    end

    methods (Test)
        function everyRecipeHasBothVersionsAndAUniqueFile(testCase)
            recipes = pipelineRecipeDefinitions();
            names = unique({recipes.name});
            testCase.verifyEqual(sort(names), sort({'FluoDynamicActivity', 'IntrinsicDynamicActivity', ...
                'SpeckleDynamicActivity', 'SpeckleStaticVesselMap'}));
            testCase.verifyEqual(numel(unique({recipes.file})), numel(recipes));
            for k = 1:numel(names)
                modes = {recipes(strcmp({recipes.name}, names{k})).mode};
                testCase.verifyEqual(sum(strcmp(modes, 'DataViewer')), sum(strcmp(modes, 'Batch')), ...
                    [names{k} ': a DataViewer and a Batch version each.']);
            end
            testCase.verifyTrue(all(endsWith({recipes.file}, '.pipe')));
            testCase.verifyTrue(all(cellfun(@(t) ~isempty(t), {recipes.title})));
        end

        function shippedFilesAreTheOnesTheDefinitionsBuild(testCase)
            built = fullfile(fileparts(testCase.DataFolder), 'rebuilt');
            buildPipelineRecipes('OutputFolder', built);
            recipes = pipelineRecipeDefinitions();
            shippedFolder = fileparts(which('listPipelineRecipes'));
            for k = 1:numel(recipes)
                shipped = fullfile(shippedFolder, recipes(k).file);
                testCase.assertTrue(isfile(shipped), ...
                    [recipes(k).file ' is missing: run buildPipelineRecipes.']);
                testCase.verifyEqual(testCase.describePipe(shipped), ...
                    testCase.describePipe(fullfile(built, recipes(k).file)), ...
                    [recipes(k).file ' is out of date: run buildPipelineRecipes.']);
            end
        end

        function batchVersionsStartWithTheImportAndEventDetection(testCase)
            recipes = pipelineRecipeDefinitions();
            for k = 1:numel(recipes)
                steps = testCase.describePipe(fullfile(fileparts(which('listPipelineRecipes')), recipes(k).file));
                functions = {steps.function};
                isBatch = strcmp(recipes(k).mode, 'Batch');
                isByEvent = strcmp(recipes(k).variant, 'ByEvent');
                testCase.verifyEqual(ismember('ImagesClassification', functions), isBatch, recipes(k).file);
                testCase.verifyEqual(ismember('getEvents', functions), isBatch && isByEvent, recipes(k).file);
                if isBatch
                    testCase.verifyEqual(functions{1}, 'ImagesClassification', recipes(k).file);
                end
                testCase.verifyEqual(ismember('split_data_by_event', functions), isByEvent, recipes(k).file);
            end
        end

        function stepsCarryTheDocumentedSettings(testCase)
            folder = fileparts(which('listPipelineRecipes'));
            steps = testCase.describePipe(fullfile(folder, 'IntrinsicDynamicActivity_ByEvent_DataViewer.pipe'));
            testCase.verifyEqual({steps.function}, {'HemoCompute', 'split_data_by_event', ...
                'apply_aggregate_function', 'split_data_by_event', 'apply_aggregate_function'});
            aggregates = steps(strcmp({steps.function}, 'apply_aggregate_function'));
            testCase.verifyEqual({aggregates.dimensionName}, {'E', 'E'});
            testCase.verifyEqual({aggregates.aggregateFcn}, {'mean', 'mean'});

            steps = testCase.describePipe(fullfile(folder, 'FluoDynamicActivity_Continuous_DataViewer.pipe'));
            testCase.verifyEqual({steps.function}, {'HemoCorrection', 'normalizeLPF'});
            testCase.verifyEqual(steps(2).SignalCutoffHz, 3);

            steps = testCase.describePipe(fullfile(folder, 'FluoDynamicActivity_ByEvent_DataViewer.pipe'));
            norm = steps(strcmp({steps.function}, 'normalizeBSLN'));
            testCase.verifyEqual(norm.normalizationMode, 'trial');
            testCase.verifyTrue(steps(1).Red && steps(1).Green && steps(1).Amber, 'all reference channels are used by default');

            steps = testCase.describePipe(fullfile(folder, 'SpeckleStaticVesselMap_DataViewer.pipe'));
            testCase.verifyEqual(steps.sType, 'Temporal');
            steps = testCase.describePipe(fullfile(folder, 'SpeckleDynamicActivity_ByEvent_DataViewer.pipe'));
            testCase.verifyTrue(steps(1).bNormalize);
        end

        function listFollowsTheMode(testCase)
            viewer = listPipelineRecipes('DataViewer');
            batch = listPipelineRecipes('Batch');
            testCase.verifyEqual(numel(viewer), 6);
            testCase.verifyEqual(numel(batch), 6);
            testCase.verifyTrue(all(strcmp({viewer.mode}, 'DataViewer')));
            testCase.verifyTrue(all(strcmp({batch.mode}, 'Batch')));
            testCase.verifyTrue(all(arrayfun(@(r) isfile(r.path), [viewer, batch])));
            testCase.verifyNumElements(listPipelineRecipes(), 12);
        end

        function aMissingFileIsLeftOutAndNoManifestGivesNothing(testCase)
            folder = fullfile(fileparts(testCase.DataFolder), 'partial');
            buildPipelineRecipes('OutputFolder', folder);
            delete(fullfile(folder, 'SpeckleStaticVesselMap_Batch.pipe'));
            batch = listPipelineRecipes('Batch', 'Folder', folder);
            testCase.verifyEqual(numel(batch), 5);
            testCase.verifyFalse(any(strcmp({batch.name}, 'SpeckleStaticVesselMap')));

            empty = listPipelineRecipes('Batch', 'Folder', fullfile(fileparts(testCase.DataFolder), 'nothing'));
            testCase.verifyEmpty(empty);
        end

        function everyRecipeLoadsAndPassesTheChecksOnMatchingData(testCase)
            % All versions, loaded the way the Load button does it.
            recipes = listPipelineRecipes();
            for k = 1:numel(recipes)
                pm = PipelineManager(testCase.DataFolder, testCase.DataFolder, testCase.ProjectRoot); %#ok<NASGU>
                evalc('pm.loadPipe(recipes(k).path);');
                evalc('report = pm.diagnosePipeline(''verbose'', false);');
                if startsWith(recipes(k).name, 'Intrinsic')
                    % The only thing missing in the test folder is the rig
                    % HemoCompute needs; the user binds it (see the docs).
                    testCase.verifyEqual(numel(report.errors), 1, recipes(k).file);
                    testCase.verifySubstring(report.errors{1}, 'rig', recipes(k).file);
                else
                    testCase.verifyTrue(report.isValid, [recipes(k).file ': ' strjoin(report.errors, ' | ')]);
                end
            end
        end
    end

    methods (Access = private)
        function steps = describePipe(testCase, pipeFile) %#ok<INUSD>
            %DESCRIBEPIPE The steps of a .pipe: function and the values of its parameters.
            pm = PipelineManager(testCase.DataFolder, '', testCase.ProjectRoot);
            evalc('pm.loadPipe(pipeFile);');
            nodes = pm.nodes(strcmpi({pm.nodes.kind}, 'stream'));
            cells = cell(1, numel(nodes));
            for k = 1:numel(nodes)
                step = struct('function', char(string(nodes(k).info.name)));
                params = nodes(k).info.parameters;
                for j = 1:numel(params)
                    if isfield(params(j), 'value') && ~isempty(params(j).value)
                        value = params(j).value;
                    else
                        value = params(j).default;
                    end
                    step.(char(string(params(j).name))) = value;
                end
                cells{k} = step;
            end
            % One struct array: every step gets every field (empty when it has none).
            allNames = cellfun(@fieldnames, cells, 'UniformOutput', false);
            allNames = unique(vertcat(allNames{:}), 'stable');
            for k = 1:numel(cells)
                for j = 1:numel(allNames)
                    if ~isfield(cells{k}, allNames{j})
                        cells{k}.(allNames{j}) = [];
                    end
                end
                cells{k} = orderfields(cells{k}, allNames);
            end
            steps = [cells{:}];
        end
    end
end
