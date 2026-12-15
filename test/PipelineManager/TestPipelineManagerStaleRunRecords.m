classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerStaleRunRecords < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERSTALERUNRECORDS A new pipeline is not judged by what an earlier one produced.
    %
    %   The manager keeps one record per step output (dataStore, keyed by node ID)
    %   while a run goes. DataViewer keeps the manager alive between runs and the
    %   graph can be replaced (Clear Pipeline, Load, Load from file history), and
    %   a new graph starts its node IDs again. The checks before a run read the
    %   axes of an upstream output from that record, so a record left by the
    %   earlier pipeline described an output the new pipeline never made.

    properties
        ProjectRoot char
        Folder char
    end

    methods (TestMethodSetup)
        function createFixtures(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fullfile(fixture.Folder, 'SaveFolder');
            mkdir(testCase.Folder);

            AcqInfoStream = struct('Width', 3, 'Height', 2, 'Length', 20, ...
                'FrameRateHz', 10, 'ExposureMsec', 1);
            AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, ...
                struct('DatFile', 'green.dat', 'Length', 20, 'FrameRateHz', 10));
            save(fullfile(testCase.Folder, 'AcqInfos.mat'), 'AcqInfoStream');

            % Y-X-T and Y-X-T-E (E = 2) with different sizes in every axis.
            saveData(fullfile(testCase.Folder, 'green.dat'), single(rand(2, 3, 20)), ...
                'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);
            saveData(fullfile(testCase.Folder, 'withE.dat'), single(rand(2, 3, 20, 2)), ...
                'DimNames', {'Y', 'X', 'T', 'E'}, 'FrameRateHz', 10);
        end
    end

    methods (Test)
        function aNewPipelineIsNotJudgedByTheOutputsOfTheEarlierOne(testCase)
            pm = PipelineManager(testCase.Folder, '', testCase.ProjectRoot);

            % First pipeline: its second step gives Y-X-T-E.
            pm.addStep('normalizeLPF', 'input', 'withE.dat');
            evalc('pm.executePipeline(''PrintSummary'', false);');

            % Second pipeline: the same step IDs, but its second step gives Y-X-T.
            evalc('pm.clearPipeline();');
            lpf = pm.addStep('normalizeLPF', 'input', 'green.dat');
            pm.addStep('split_data_by_event', 'input', lpf);

            message = '';
            try
                evalc('pm.executePipeline(''PrintSummary'', false);');
            catch exception
                message = exception.message;
            end

            testCase.verifyFalse(contains(message, 'will have axes'), ...
                ['the axes of the earlier pipeline were used: ' message]);
        end

        function theChecksBetweenRunsAreNotJudgedByTheEarlierPipelineEither(testCase)
            pm = PipelineManager(testCase.Folder, '', testCase.ProjectRoot);
            pm.addStep('normalizeLPF', 'input', 'withE.dat');
            evalc('pm.executePipeline(''PrintSummary'', false);');

            evalc('pm.clearPipeline();');
            lpf = pm.addStep('normalizeLPF', 'input', 'green.dat');
            pm.addStep('split_data_by_event', 'input', lpf);

            evalc('report = pm.diagnosePipeline(''verbose'', false);');
            messages = strjoin(cellstr(string(report.errors)), ' ');
            testCase.verifyFalse(contains(messages, 'will have axes'), ...
                ['the axes of the earlier pipeline were used: ' messages]);
        end
    end
end
