classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerFromFileHistory < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERFROMFILEHISTORY A pipeline rebuilt from the history of a result file.
    %
    %   PipelineManager.loadPipelineFromFileHistory reads the processing history
    %   recorded for a file in the dataHistory.mat of its folder and rebuilds the
    %   steps (functions, order, connections and parameter values) in a manager.
    %
    %   A small real pipeline (normalizeLPF with a changed cutoff, then an
    %   aggregation over T) is run once to produce the history.

    properties
        ProjectRoot char
        SaveFolder char
        ResultFile char
    end

    methods (TestClassSetup)
        function runSourcePipeline(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.SaveFolder = fullfile(fixture.Folder, 'SaveFolder');
            mkdir(testCase.SaveFolder);

            AcqInfoStream = struct('Width', 3, 'Height', 2, 'Length', 60, ...
                'FrameRateHz', 10, 'ExposureMsec', 1);
            AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, ...
                struct('DatFile', 'green.dat', 'Length', 60, 'FrameRateHz', 10));
            save(fullfile(testCase.SaveFolder, 'AcqInfos.mat'), 'AcqInfoStream');
            saveData(fullfile(testCase.SaveFolder, 'green.dat'), ...
                single(rand(2, 3, 60)), 'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);

            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            lpf = pm.addStep('normalizeLPF', 'input', 'green.dat');
            pm.setParameterValue(lpf, 'SignalCutoffHz', 2);
            aggregate = pm.addStep('apply_aggregate_function', 'input', lpf);
            pm.setParameterValue(aggregate, 'dimensionName', 'T');
            evalc('pm.executePipeline(''PrintSummary'', false);');

            % The result is the file with the longest recorded history.
            recorded = load(fullfile(testCase.SaveFolder, 'dataHistory.mat'));
            [~, longest] = max(arrayfun(@(e) numel(e.info), recorded.dataHistory));
            testCase.ResultFile = fullfile(testCase.SaveFolder, recorded.dataHistory(longest).file);
            testCase.assertTrue(isfile(testCase.ResultFile), 'the source run must produce the result file');
            % FileSource, normalizeLPF, apply_aggregate_function
            testCase.assertEqual(numel(recorded.dataHistory(longest).info), 3);
        end
    end

    methods (Test)
        function rebuildsStepsConnectionsAndParameters(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);

            report = pm.loadPipelineFromFileHistory(testCase.ResultFile);

            [~, resultName, resultExt] = fileparts(testCase.ResultFile);
            testCase.verifyEqual(report.file, [resultName resultExt]);
            testCase.verifyEqual(report.steps(:).', {'normalizeLPF_1', 'apply_aggregate_function_1'});
            testCase.verifyEmpty(report.notRestored);
            testCase.verifyEmpty(report.skipped);

            names = {pm.nodes.name};
            lpf = pm.nodes(strcmp(names, 'normalizeLPF_1'));
            aggregate = pm.nodes(strcmp(names, 'apply_aggregate_function_1'));
            testCase.verifyEqual(iValue(lpf, 'SignalCutoffHz'), 2, 'the changed value is restored');
            testCase.verifyEqual(iValue(lpf, 'Normalize'), iDefault(lpf, 'Normalize'), ...
                'an unchanged value stays the default');
            testCase.verifyEqual(iValue(aggregate, 'dimensionName'), 'T');

            % lpf reads a file source; the aggregation reads lpf.
            sourceOf = @(node) pm.nodes([pm.nodes.id] == ...
                pm.connections([pm.connections.targetNodeID] == node.id).sourceNodeID);
            testCase.verifyEqual(char(string(sourceOf(aggregate).name)), 'normalizeLPF_1');
            testCase.verifyEqual(char(string(sourceOf(lpf).kind)), 'folder');
        end

        function aRebuiltPipelineIsValid(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            pm.loadPipelineFromFileHistory(testCase.ResultFile);
            evalc('diagnosis = pm.diagnosePipeline(''verbose'', false);');
            testCase.verifyTrue(diagnosis.isValid);
        end

        function replacesWhatWasThere(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            pm.addStep('normalizeLPF', 'input', 'green.dat');

            pm.loadPipelineFromFileHistory(testCase.ResultFile);

            streamNames = {pm.nodes(strcmp({pm.nodes.kind}, 'stream')).name};
            testCase.verifyEqual(streamNames, {'normalizeLPF_1', 'apply_aggregate_function_1'});
        end

        function failsClearlyWithoutHistory(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);

            testCase.verifyError(@() pm.loadPipelineFromFileHistory(fullfile(testCase.SaveFolder, 'green.dat')), ...
                'PipelineManager:loadPipelineFromFileHistory:NoHistory');

            emptyFolder = fullfile(fileparts(testCase.SaveFolder), 'empty');
            mkdir(emptyFolder);
            testCase.verifyError(@() pm.loadPipelineFromFileHistory(fullfile(emptyFolder, 'x.dat')), ...
                'PipelineManager:loadPipelineFromFileHistory:NoHistory');
        end

        function stepsTheLastOneDoesNotDependOnAreLeftOut(testCase)
            % The history of a result also lists the import that produced the file
            % its first step read. That step has no data input and nothing reads it.
            recorded = load(fullfile(testCase.SaveFolder, 'dataHistory.mat'));
            dataHistory = recorded.dataHistory;
            for k = 1:numel(dataHistory)
                importStep = dataHistory(k).info(1);
                importStep.name = 'ImagesClassification';
                dataHistory(k).info = [importStep; dataHistory(k).info];
            end
            folder = testCase.copyHistory(dataHistory, 'withImport');

            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            report = pm.loadPipelineFromFileHistory(fullfile(folder, resultNameOf(testCase)));

            testCase.verifyEqual(report.skipped, {'ImagesClassification'});
            testCase.verifyEqual(report.steps(:).', {'normalizeLPF_1', 'apply_aggregate_function_1'});
            testCase.verifyFalse(any(strcmp({pm.nodes.name}, 'ImagesClassification_1')));
        end

        function tagsOfAnEarlierStepOfTheSameFunctionAreFollowed(testCase)
            % An earlier, unrelated normalizeLPF makes the one that counts
            % normalizeLPF_2 in the history; the rebuilt pipeline calls it _1.
            recorded = load(fullfile(testCase.SaveFolder, 'dataHistory.mat'));
            dataHistory = recorded.dataHistory;
            for k = 1:numel(dataHistory)
                info = dataHistory(k).info;
                stale = info(strcmp({info.name}, 'normalizeLPF'));
                aggregate = strcmp({info.name}, 'apply_aggregate_function');
                inputNames = {info(aggregate).inputs.name};
                info(aggregate).inputs(strcmp(inputNames, 'data')).source = 'normalizeLPF_2:outData';
                dataHistory(k).info = [info(1); stale; info(2:end)];
            end
            folder = testCase.copyHistory(dataHistory, 'withTwoFilters');

            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            report = pm.loadPipelineFromFileHistory(fullfile(folder, resultNameOf(testCase)));

            testCase.verifyEqual(report.skipped, {'normalizeLPF'});
            testCase.verifyEqual(report.steps(:).', {'normalizeLPF_1', 'apply_aggregate_function_1'});
            aggregateNode = pm.nodes(strcmp({pm.nodes.name}, 'apply_aggregate_function_1'));
            source = pm.connections([pm.connections.targetNodeID] == aggregateNode.id);
            testCase.verifyEqual(char(string(pm.nodes([pm.nodes.id] == source.sourceNodeID).name)), 'normalizeLPF_1');
        end

        function aMissingFunctionChangesNothing(testCase)
            folder = fullfile(fileparts(testCase.SaveFolder), 'broken');
            mkdir(folder);
            recorded = load(fullfile(testCase.SaveFolder, 'dataHistory.mat'));
            dataHistory = recorded.dataHistory;
            for k = 1:numel(dataHistory)
                dataHistory(k).info(1).name = 'doesNotExistAnymore';
            end
            save(fullfile(folder, 'dataHistory.mat'), 'dataHistory');

            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('normalizeLPF', 'input', 'green.dat');

            testCase.verifyError(@() pm.loadPipelineFromFileHistory(fullfile(folder, resultNameOf(testCase))), ...
                'PipelineManager:loadPipelineFromFileHistory:MissingFunctions');
            testCase.verifyTrue(any(strcmp({pm.nodes.name}, tag)), 'the pipeline is left as it was');
        end
    end

    methods
        function folder = copyHistory(testCase, dataHistory, name)
            % A folder holding only the given history (the result file is not needed).
            folder = fullfile(fileparts(testCase.SaveFolder), name);
            mkdir(folder);
            save(fullfile(folder, 'dataHistory.mat'), 'dataHistory');
        end
    end
end

function value = iValue(node, name)
params = node.info.parameters;
value = params(strcmp({params.name}, name)).value;
end

function value = iDefault(node, name)
params = node.info.parameters;
value = params(strcmp({params.name}, name)).default;
end

function name = resultNameOf(testCase)
[~, base, ext] = fileparts(testCase.ResultFile);
name = [base ext];
end
