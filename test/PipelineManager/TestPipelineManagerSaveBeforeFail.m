classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerSaveBeforeFail < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERSAVEBEFOREFAIL "Save data before error" keeps the input of a failed step.
    %
    %   When a step fails and b_saveDataBeforeFail is on, the data the failed
    %   step was fed is saved as "<name>_recovered_before_<step>". apply_aggregate_function
    %   on a .dat returns a file, which the manager holds only as a temporary
    %   file (no RAM value): that data must be recovered too, not deleted with
    %   the temporary files.
    %
    %   Data is 2 x 3 x 4 x 2 (Y, X, T, E): non-square, distinct axes.

    properties
        ProjectRoot char
        SaveFolder char
        SourceFile char
        SourceData single
    end

    methods (TestClassSetup)
        function resolveProjectRoot(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
        end
    end

    methods (TestMethodSetup)
        function createFixtures(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.SaveFolder = fullfile(fixture.Folder, 'SaveFolder');
            mkdir(testCase.SaveFolder);

            AcqInfoStream = struct('Width', 3, 'Height', 2, 'Length', 4, ...
                'FrameRateHz', 10, 'ExposureMsec', 1);
            AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, ...
                struct('DatFile', 'green.dat', 'Length', 4, 'FrameRateHz', 10));
            save(fullfile(testCase.SaveFolder, 'AcqInfos.mat'), 'AcqInfoStream');
            testCase.SourceFile = fullfile(testCase.SaveFolder, 'green.dat');
            testCase.SourceData = single(reshape(1:48, [2 3 4 2]));
            saveData(testCase.SourceFile, testCase.SourceData, ...
                'DimNames', {'Y', 'X', 'T', 'E'}, 'FrameRateHz', 10);

            parserFolder = iCreateFixtureCategory(testCase.ProjectRoot);
            testCase.addTeardown(@() iRemoveFixtureCategory(parserFolder, testCase.ProjectRoot));
        end
    end

    methods (Test)
        function fileBackedInputOfFailedStepIsRecovered(testCase)
            pm = testCase.newFailingPipeline(true);
            pm.executePipeline('LeafOutputPolicy', 'saveLeaves', 'PrintSummary', false);

            recovered = dir(fullfile(testCase.SaveFolder, '*_recovered_before_pmFailStep*'));
            testCase.assertNumElements(recovered, 1, ...
                'The aggregated data the failed step was fed must be saved.');
            result = loadData(fullfile(testCase.SaveFolder, recovered.name));
            testCase.verifyEqual(single(result), ...
                single(squeeze(mean(testCase.SourceData, 3))),'AbsTol', single(1e-5), ...
                'The recovery file must hold the data the failed step was fed.');
            testCase.verifyEmpty(dir(fullfile(testCase.SaveFolder, 'PMTMP_*')), ...
                'No temporary file may remain.');
        end

        function nothingIsSavedWhenOptionIsOff(testCase)
            pm = testCase.newFailingPipeline(false);
            pm.executePipeline('LeafOutputPolicy', 'saveLeaves', 'PrintSummary', false);

            testCase.verifyEmpty(dir(fullfile(testCase.SaveFolder, '*_recovered_before_*')));
        end
    end

    methods
        function pm = newFailingPipeline(testCase, saveBeforeFail)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            pm.b_saveDataBeforeFail = saveBeforeFail;
            tagA = pm.addStep('apply_aggregate_function', 'input', testCase.SourceFile);
            pm.addStep('pmFailStep', 'input', sprintf('%s:outData', tagA));
        end
    end
end

function parserFolder = iCreateFixtureCategory(projectRoot)
% PipelineManager discovers functions under Analysis/: copy the fixture into a
% temporary category there (createAnalysisFixtureCategory).
fixtureFolder = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
names = {'pmFailStep'};
files = struct('name', names, 'source', fullfile(fixtureFolder, strcat(names, '.m')));
parserFolder = createAnalysisFixtureCategory(projectRoot, files);
end

function iRemoveFixtureCategory(parserFolder, projectRoot)
analysisFolder = fullfile(projectRoot, 'Analysis');
if ~startsWith(parserFolder, [analysisFolder filesep], 'IgnoreCase', true)
    error('Umitoolbox:TestPipelineManagerSaveBeforeFail:UnsafeCleanupPath', ...
        'Refusing to remove a folder outside Analysis.');
end
clear pmFailStep
if any(strcmp(strsplit(path, pathsep), parserFolder))
    rmpath(parserFolder);
end
if isfolder(parserFolder)
    rmdir(parserFolder, 's');
end
end
