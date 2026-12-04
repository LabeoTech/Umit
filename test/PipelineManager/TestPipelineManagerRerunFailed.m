classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerRerunFailed < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERRERUNFAILED Re-running only the folders that failed.
    %
    %   The fixture pmRerunStep fails in any SaveFolder that holds FAIL.flag and
    %   counts its real executions per run in getappdata(0, 'pmRerunLog').
    %   Folders are deliberately non-square (Y ~= X).

    properties
        ProjectRoot char
        Folders cell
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
            testCase.Folders = cell(1, 3);
            for k = 1:3
                folder = fullfile(fixture.Folder, sprintf('Save%d', k));
                mkdir(folder);
                AcqInfoStream = struct('Width', 3, 'Height', 2, 'Length', 4, ...
                    'FrameRateHz', 10, 'ExposureMsec', 1);
                AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, ...
                    struct('DatFile', 'green.dat', 'Length', 4, 'FrameRateHz', 10));
                save(fullfile(folder, 'AcqInfos.mat'), 'AcqInfoStream');
                saveData(fullfile(folder, 'green.dat'), single(reshape(1:24, [2 3 4])), ...
                    'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);
                testCase.Folders{k} = folder;
            end

            fixtureFolder = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            files = struct('name', {'pmRerunStep'}, ...
                'source', {fullfile(fixtureFolder, 'pmRerunStep.m')});
            parserFolder = createAnalysisFixtureCategory(testCase.ProjectRoot, files);
            testCase.addTeardown(@() iRemoveFixtureCategory(parserFolder, testCase.ProjectRoot));

            setappdata(0, 'pmRerunLog', struct());
            testCase.addTeardown(@() setappdata(0, 'pmRerunLog', struct()));
        end
    end

    methods (Test)
        function rerunProcessesOnlyFailedFolders(testCase)
            for k = [1 3]
                iWriteFlag(testCase.Folders{k});
            end
            pm = PipelineManager(testCase.Folders, '', testCase.ProjectRoot);
            pm.addStep('pmRerunStep', 'input', 'green.dat');

            r1 = pm.executePipeline('LeafOutputPolicy', 'saveLeaves', 'PrintSummary', false);
            testCase.verifyEqual(r1.folderSummary.nFailed, 2);
            testCase.verifyEqual(pm.getFailedFolderIndices(), [1 3]);
            testCase.verifyEqual(iCalls(), 1, 'Only folder 2 can run in the first pass.');

            for k = [1 3]
                delete(fullfile(testCase.Folders{k}, 'FAIL.flag'));
            end
            r2 = pm.rerunFailedFolders('LeafOutputPolicy', 'saveLeaves', 'PrintSummary', false);

            testCase.verifyEqual(r2.folderSummary.nSelected, 2);
            testCase.verifyEqual(r2.folderSummary.nCompleted, 2);
            testCase.verifyEqual(iCalls(), 3, 'The healthy folder must not run again.');
            testCase.verifyEqual(height(r2.globalPipeLog), 2);
            testCase.verifyEmpty(pm.getFailedFolderIndices());
        end

        function fullListIsRestoredAfterSubsetRun(testCase)
            iWriteFlag(testCase.Folders{2});
            pm = PipelineManager(testCase.Folders, '', testCase.ProjectRoot);
            pm.addStep('pmRerunStep', 'input', 'green.dat');
            pm.executePipeline('LeafOutputPolicy', 'saveLeaves', 'PrintSummary', false);

            pm.executePipeline('LeafOutputPolicy', 'saveLeaves', 'PrintSummary', false, 'Folders', 2);

            testCase.verifyEqual(pm.SaveFolderList(:)', testCase.Folders);
        end

        function rerunWithoutFailuresThrows(testCase)
            pm = PipelineManager(testCase.Folders, '', testCase.ProjectRoot);
            pm.addStep('pmRerunStep', 'input', 'green.dat');
            pm.executePipeline('LeafOutputPolicy', 'saveLeaves', 'PrintSummary', false);

            testCase.verifyError(@() pm.rerunFailedFolders('PrintSummary', false), ...
                'Umitoolbox:PipelineManager:NoFailedFolders');
        end

        function invalidFolderIndexThrows(testCase)
            pm = PipelineManager(testCase.Folders, '', testCase.ProjectRoot);
            pm.addStep('pmRerunStep', 'input', 'green.dat');
            testCase.verifyError(@() pm.executePipeline('Folders', 9, 'PrintSummary', false), ...
                'PipelineManager:executePipeline:InvalidFolderIndex');
        end
    end
end

function iWriteFlag(folder)
fid = fopen(fullfile(folder, 'FAIL.flag'), 'w');
fclose(fid);
end

function n = iCalls()
callLog = getappdata(0, 'pmRerunLog');
if isstruct(callLog) && isfield(callLog, 'pmRerunStep')
    n = callLog.pmRerunStep;
else
    n = 0;
end
end

function iRemoveFixtureCategory(parserFolder, projectRoot)
analysisFolder = fullfile(projectRoot, 'Analysis');
if ~startsWith(parserFolder, [analysisFolder filesep], 'IgnoreCase', true)
    error('Umitoolbox:TestPipelineManagerRerunFailed:UnsafeCleanupPath', ...
        'Refusing to remove a folder outside Analysis.');
end
clear pmRerunStep
if any(strcmp(strsplit(path, pathsep), parserFolder))
    rmpath(parserFolder);
end
if isfolder(parserFolder)
    rmdir(parserFolder, 's');
end
end
