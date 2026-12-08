classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerPreflightContext < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERPREFLIGHTCONTEXT The extended 'preflight' protocol.
    %
    %   PipelineManager calls fcn('preflight', SaveFolder, parameters, context)
    %   with the RawFolder of each folder and the files the rest of the
    %   pipeline expects from the step, and merges the optional outcome
    %   warnings. A channel the pipeline needs but a folder will not produce
    %   blocks that folder only. Fixtures: pmPreflightInitializer (channels
    %   depend on the RawFolder) and pmSkipStepA (a data consumer).
    %
    %   Data is 1 x 1 x 1 (a single sample); only the file names matter here.

    properties
        ProjectRoot char
        Root char
    end

    methods (TestClassSetup)
        function resolveProjectRoot(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
        end
    end

    methods (TestMethodSetup)
        function createWorkspace(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Root = fixture.Folder;
            setappdata(0, 'pmPreflightLog', {});
            testCase.addTeardown(@() rmappdata(0, 'pmPreflightLog'));

            parserFolder = iCreateFixtureCategory(testCase.ProjectRoot);
            testCase.addTeardown(@() iRemoveFixtureCategory(parserFolder, testCase.ProjectRoot));
        end
    end

    methods (Test)
        function contextCarriesRawFolderStepAndExpectedFiles(testCase)
            [saveFolder, rawFolder] = testCase.newPair('A', true);
            pm = testCase.buildPipeline({saveFolder}, {rawFolder}, 'beta.dat');

            % addStep validates the graph too: count only the explicit call.
            setappdata(0, 'pmPreflightLog', {});
            [tf, report] = pm.validateNodePreflight('throwOnError', false);

            testCase.verifyTrue(tf);
            testCase.verifyEmpty(report.errors);
            log = getappdata(0, 'pmPreflightLog');
            testCase.assertNumElements(log, 1);
            context = log{1};
            testCase.verifySubstring(context.RawFolder, 'rawA');
            testCase.verifyEqual(context.StepName, 'pmPreflightInitializer_1');
            testCase.assertNumElements(context.ExpectedFiles, 1);
            testCase.verifyEqual(context.ExpectedFiles.file, 'beta.dat');
            testCase.verifyEqual(context.ExpectedFiles.consumer, 'pmSkipStepA_1');
            testCase.verifyEqual(context.ExpectedFiles.kind, 'connection');
        end

        function missingChannelBlocksOnlyThatFolder(testCase)
            [saveA, rawA] = testCase.newPair('A', true);    % produces beta.dat
            [saveB, rawB] = testCase.newPair('B', false);   % does not
            pm = testCase.buildPipeline({saveA, saveB}, {rawA, rawB}, 'beta.dat');

            [tf, report] = pm.validateNodePreflight('throwOnError', false);

            testCase.verifyFalse(tf);
            testCase.assertNumElements(report.folderErrors, 1);
            testCase.verifyEqual(report.folderErrors.saveFolder, pm.SaveFolderList{2});
            testCase.verifySubstring(report.folderErrors.message, 'beta.dat');
            testCase.verifySubstring(report.folderErrors.message, 'pmPreflightInitializer_1');
        end

        function runSkipsTheAffectedFolderAndRunsTheOthers(testCase)
            [saveA, rawA] = testCase.newPair('A', true);
            [saveB, rawB] = testCase.newPair('B', false);
            pm = testCase.buildPipeline({saveA, saveB}, {rawA, rawB}, 'beta.dat');
            pm.b_skipSteps = false;

            testCase.verifyWarning(@() pm.executePipeline('PrintSummary', false), ...
                'PipelineManager:executePipeline:FolderFailed');

            testCase.verifyTrue(isfile(fullfile(saveA, 'beta.dat')), ...
                'The folder that has the channel still runs.');
            testCase.verifyFalse(isfile(fullfile(saveB, 'alpha.dat')), ...
                'No step runs in the folder that lacks the channel.');
            testCase.verifyFalse(isfile(fullfile(saveB, 'AcqInfos.mat')));
        end

        function everyFolderFailingStaysAnError(testCase)
            [saveB, rawB] = testCase.newPair('B', false);
            pm = testCase.buildPipeline({saveB}, {rawB}, 'beta.dat');

            report = pm.diagnosePipeline('verbose', false);

            testCase.verifyFalse(report.isValid);
            testCase.verifyTrue(any(contains(report.errors, 'beta.dat')));
        end

        function demotedToWarningWhenAnotherFolderCanRun(testCase)
            [saveA, rawA] = testCase.newPair('A', true);
            [saveB, rawB] = testCase.newPair('B', false);
            pm = testCase.buildPipeline({saveA, saveB}, {rawA, rawB}, 'beta.dat');

            report = pm.diagnosePipeline('verbose', false);

            testCase.verifyTrue(report.isValid);
            testCase.verifyTrue(any(contains(report.warnings, ...
                'This folder will be skipped and logged as Failed')));
            testCase.verifyTrue(any(contains(report.warnings, 'beta.dat')));
        end

        function outcomeWarningsReachTheReport(testCase)
            [saveFolder, rawFolder] = testCase.newPair('A', true);
            fclose(fopen(fullfile(rawFolder, 'warn.flag'), 'w'));
            pm = testCase.buildPipeline({saveFolder}, {rawFolder}, 'alpha.dat');

            [tf, report] = pm.validateNodePreflight('throwOnError', false);

            testCase.verifyTrue(tf);
            testCase.assertNumElements(report.warnings, 1);
            testCase.verifySubstring(report.warnings{1}, 'preflight warning');
            testCase.verifySubstring(report.warnings{1}, 'fixture warning');
            testCase.verifySubstring(report.warnings{1}, 'pmPreflightInitializer_1');
        end

        function aMissingRawFolderIsPassedAsMissing(testCase)
            saveFolder = fullfile(testCase.Root, 'saveOnly');
            mkdir(saveFolder);
            pm = testCase.buildPipeline({saveFolder}, {'Missing'}, 'beta.dat');

            setappdata(0, 'pmPreflightLog', {});
            [tf, ~] = pm.validateNodePreflight('throwOnError', false);

            testCase.verifyTrue(tf);
            log = getappdata(0, 'pmPreflightLog');
            testCase.assertNumElements(log, 1);
            testCase.verifyEqual(log{1}.RawFolder, 'Missing');
        end

        function pipelineSavedBeforeTheFlagStillGetsThePreflight(testCase)
            [saveB, rawB] = testCase.newPair('B', false);
            pm = testCase.buildPipeline({saveB}, {rawB}, 'beta.dat');
            pipeFile = fullfile(testCase.Root, 'old.pipe');
            pm.savePipe(pipeFile);

            % Pretend the pipeline was saved when the function had not
            % declared a preflight yet: node.info keeps the saved value.
            S = load(pipeFile, '-mat');
            for k = 1:numel(S.pipeStruct.nodes)
                if isfield(S.pipeStruct.nodes(k), 'info') && ...
                        isfield(S.pipeStruct.nodes(k).info, 'supportsPreflight')
                    S.pipeStruct.nodes(k).info.supportsPreflight = false;
                end
            end
            save(pipeFile, '-struct', 'S', '-mat');

            loaded = PipelineManager({saveB}, {rawB}, testCase.ProjectRoot);
            loaded.loadPipe(pipeFile);
            [tf, report] = loaded.validateNodePreflight('throwOnError', false);

            testCase.verifyFalse(tf);
            testCase.verifyTrue(any(contains(report.errors, 'beta.dat')));
        end

        function fileSourceOfAnInitializerPipelineIsExpected(testCase)
            % A .dat file source in a pipeline with the initializer: the
            % initializer re-imports the folder and deletes the old .dat files.
            [saveFolder, rawFolder] = testCase.newPair('A', false);
            writeTestDat(fullfile(saveFolder, 'beta.dat'), single(1), 1, 1);
            AcqInfoStream = struct('Width', 1, 'Height', 1, 'Length', 1, ...
                'FrameRateHz', 1, 'ExposureMsec', 1);
            AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, struct( ...
                'DatFile', 'beta.dat', 'Length', 1, 'FrameRateHz', 1));
            save(fullfile(saveFolder, 'AcqInfos.mat'), 'AcqInfoStream', '-mat');

            pm = PipelineManager({saveFolder}, {rawFolder}, testCase.ProjectRoot);
            pm.addStep('pmPreflightInitializer');
            pm.addStep('pmSkipStepA', 'input', 'beta.dat');

            setappdata(0, 'pmPreflightLog', {});
            [tf, report] = pm.validateNodePreflight('throwOnError', false);

            log = getappdata(0, 'pmPreflightLog');
            testCase.assertNotEmpty(log);
            kinds = {log{end}.ExpectedFiles.kind};
            testCase.verifyTrue(any(strcmp(kinds, 'fileSource')));
            testCase.verifyFalse(tf);
            testCase.verifyTrue(any(contains(report.errors, 'beta.dat')));
        end

        function availabilityListsWhatTheFoldersProduce(testCase)
            [saveA, rawA] = testCase.newPair('A', true);    % alpha + beta
            [saveB, rawB] = testCase.newPair('B', false);   % alpha only
            pm = testCase.buildPipeline({saveA, saveB}, {rawA, rawB}, 'alpha.dat');
            nodeID = pm.nodes(strcmp({pm.nodes.name}, 'pmPreflightInitializer_1')).id;

            availability = pm.getStepOutputFileAvailability(nodeID);

            testCase.verifyTrue(availability.known);
            testCase.verifyEqual(availability.files, {'alpha.dat', 'beta.dat'});
            testCase.verifyEqual(availability.nFoldersByFile, [2 1]);
            testCase.verifyEqual(availability.nFolders, 2);
        end

        function availabilityIsUnknownWhenNothingCanAnswer(testCase)
            saveFolder = fullfile(testCase.Root, 'saveOnly');
            mkdir(saveFolder);
            pm = testCase.buildPipeline({saveFolder}, {'Missing'}, 'alpha.dat');
            initializerID = pm.nodes(strcmp({pm.nodes.name}, 'pmPreflightInitializer_1')).id;
            consumerID = pm.nodes(strcmp({pm.nodes.name}, 'pmSkipStepA_1')).id;

            testCase.verifyFalse(pm.getStepOutputFileAvailability(initializerID).known, ...
                'A Missing RawFolder gives no answer.');
            testCase.verifyFalse(pm.getStepOutputFileAvailability(consumerID).known, ...
                'A function without a preflight gives no answer.');
            testCase.verifyFalse(pm.getStepOutputFileAvailability(9999).known, ...
                'An unknown node gives no answer.');
        end

        function stepsWithoutPreflightAreUntouched(testCase)
            [saveFolder, rawFolder] = testCase.newPair('A', true);
            pm = PipelineManager({saveFolder}, {rawFolder}, testCase.ProjectRoot);
            writeTestDat(fullfile(saveFolder, 'green.dat'), single(1), 1, 1);
            AcqInfoStream = struct('Width', 1, 'Height', 1, 'Length', 1, ...
                'FrameRateHz', 1, 'ExposureMsec', 1);
            AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, struct( ...
                'DatFile', 'green.dat', 'Length', 1, 'FrameRateHz', 1));
            save(fullfile(saveFolder, 'AcqInfos.mat'), 'AcqInfoStream', '-mat');
            pm.addStep('pmSkipStepA', 'input', 'green.dat');

            [tf, report] = pm.validateNodePreflight('throwOnError', false);

            testCase.verifyTrue(tf);
            testCase.verifyEmpty(report.errors);
            testCase.verifyEmpty(report.warnings);
            testCase.verifyEmpty(getappdata(0, 'pmPreflightLog'));
        end
    end

    methods (Access = private)
        function [saveFolder, rawFolder] = newPair(testCase, label, producesBeta)
            saveFolder = fullfile(testCase.Root, ['save' label]);
            rawFolder = fullfile(testCase.Root, ['raw' label]);
            mkdir(saveFolder);
            mkdir(rawFolder);
            if producesBeta
                fclose(fopen(fullfile(rawFolder, 'beta.flag'), 'w'));
            end
        end

        function pm = buildPipeline(testCase, saveFolders, rawFolders, channel)
            %BUILDPIPELINE Initializer feeding a consumer through one channel.
            pm = PipelineManager(saveFolders, rawFolders, testCase.ProjectRoot);
            pm.addStep('pmPreflightInitializer');
            pm.addStep('pmSkipStepA', 'input', ...
                sprintf('pmPreflightInitializer_1:%s', channel));
        end
    end
end

function parserFolder = iCreateFixtureCategory(projectRoot)
% PipelineManager discovers functions under Analysis/: copy the fixtures into a
% temporary category there (createAnalysisFixtureCategory).
fixtureFolder = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
names = {'pmPreflightInitializer', 'pmSkipStepA'};
files = struct('name', names, 'source', fullfile(fixtureFolder, strcat(names, '.m')));
parserFolder = createAnalysisFixtureCategory(projectRoot, files);
end

function iRemoveFixtureCategory(parserFolder, projectRoot)
analysisFolder = fullfile(projectRoot, 'Analysis');
if ~startsWith(parserFolder, [analysisFolder filesep], 'IgnoreCase', true)
    error('Umitoolbox:TestPipelineManagerPreflightContext:UnsafeCleanupPath', ...
        'Refusing to remove a folder outside Analysis.');
end
clear pmPreflightInitializer pmSkipStepA
if any(strcmp(strsplit(path, pathsep), parserFolder))
    rmpath(parserFolder);
end
if isfolder(parserFolder)
    rmdir(parserFolder, 's');
end
end
