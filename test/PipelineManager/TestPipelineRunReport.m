classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineRunReport < matlab.unittest.TestCase
    %TESTPIPELINERUNREPORT The reduced summary of a pipeline run and its exported report.
    %
    %   PipelineRunReport turns the result of PipelineManager.executePipeline into
    %   folders (with step counts, files, issues and short/full error messages),
    %   steps, warnings and created files. The runs here use a small real pipeline
    %   (normalizeLPF, then an aggregation or split_data_by_event) on two folders.

    properties
        ProjectRoot char
        Root char
        Folders cell
    end

    methods (TestMethodSetup)
        function createFolders(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Root = fixture.Folder;
            testCase.Folders = {fullfile(testCase.Root, 'a_save'), fullfile(testCase.Root, 'b_save')};
            for k = 1:2
                mkdir(testCase.Folders{k});
                AcqInfoStream = struct('Width', 3, 'Height', 2, 'Length', 20, ...
                    'FrameRateHz', 10, 'ExposureMsec', 1);
                AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, ...
                    struct('DatFile', 'green.dat', 'Length', 20, 'FrameRateHz', 10));
                save(fullfile(testCase.Folders{k}, 'AcqInfos.mat'), 'AcqInfoStream');
                saveData(fullfile(testCase.Folders{k}, 'green.dat'), single(rand(2, 3, 20)), ...
                    'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);
            end
        end
    end

    methods (Test)
        function reportsWhichStepsRanAndWhichFilesWereCreated(testCase)
            pm = testCase.newManager();
            lpf = pm.addStep('normalizeLPF', 'input', 'green.dat');
            pm.addStep('apply_aggregate_function', 'input', lpf);
            evalc('result = pm.executePipeline(''PrintSummary'', false);');

            report = PipelineRunReport.fromResult(result);

            testCase.verifyEqual(report.outcome, 'completed');
            testCase.verifyEqual(report.outcomeText, 'completed');
            testCase.verifyEqual(report.severity, 'ok');
            testCase.verifyEqual(report.folders.Folder.', ["a_save", "b_save"]);
            testCase.verifyEqual(report.folders.Status.', ["completed", "completed"]);
            testCase.verifyEqual(report.folders.StepsText.', ["2 run", "2 run"]);
            testCase.verifyEqual(report.steps.Outcome.', repmat("Run", 1, 4));
            testCase.verifyEqual(report.steps.Step.', ...
                ["normalizeLPF_1", "apply_aggregate_function_1", "normalizeLPF_1", "apply_aggregate_function_1"]);
            testCase.verifyEqual(report.folders.NFiles.', [1 1]);
            testCase.verifyEqual(sort(report.files.Folder.'), ["a_save", "b_save"]);
            testCase.verifyEqual(report.counts.nCompleted, 2);
            testCase.verifyMatches(report.headline, '^2 folder\(s\): 2 completed\.');
            testCase.verifyEqual(report.pipelineSteps.', ...
                ["normalizeLPF_1 (normalizeLPF)", "apply_aggregate_function_1 (apply_aggregate_function)"]);
        end

        function aSecondRunReusesEverythingAndSaysSo(testCase)
            pm = testCase.newManager();
            lpf = pm.addStep('normalizeLPF', 'input', 'green.dat');
            pm.addStep('apply_aggregate_function', 'input', lpf);
            evalc('pm.executePipeline(''PrintSummary'', false);');
            evalc('result = pm.executePipeline(''PrintSummary'', false);');

            report = PipelineRunReport.fromResult(result);

            testCase.verifyEqual(report.folders.StepsText.', ["all reused", "all reused"]);
            testCase.verifyEqual(report.steps.Outcome.', repmat("Reused existing output", 1, 4));
            testCase.verifyEqual(report.counts.nFiles, 0, 'nothing new was created');
        end

        function aFailedFolderKeepsTheShortAndTheFullMessage(testCase)
            % split_data_by_event needs events.mat, which the folders do not have.
            pm = testCase.newManager();
            lpf = pm.addStep('normalizeLPF', 'input', 'green.dat');
            pm.addStep('split_data_by_event', 'input', lpf);
            evalc('result = pm.executePipeline(''PrintSummary'', false);');

            report = PipelineRunReport.fromResult(result);

            % The first step ran and the second failed: the log calls that partially executed.
            testCase.verifyEqual(report.folders.Status.', ["completed with errors", "completed with errors"]);
            testCase.verifyTrue(all(report.folders.HasError));
            testCase.verifyTrue(all(strlength(report.folders.ShortMessage) > 0));
            testCase.verifyGreaterThanOrEqual(strlength(report.folders.LongMessage(1)), ...
                strlength(report.folders.ShortMessage(1)));
            failed = report.steps(report.steps.Outcome == "Failed", :);
            testCase.verifyEqual(failed.Step.', ["split_data_by_event_1", "split_data_by_event_1"]);
            testCase.verifyEqual(report.steps.Outcome(1:2).', ["Run", "Failed"]);
            testCase.verifyEqual(report.severity, 'warn');
            testCase.verifyMatches(report.headline, '2 with errors');

            text = PipelineRunReport.toText(report);
            testCase.verifySubstring(text, '[COMPLETED WITH ERRORS] a_save');
            % The full message is written line by line, indented, and not shortened.
            for line = splitlines(report.folders.LongMessage(1)).'
                if strlength(strtrim(line)) > 0
                    testCase.verifySubstring(text, char(strtrim(line)));
                end
            end
            testCase.verifySubstring(text, 'split_data_by_event_1');
        end

        function theReportIsWrittenAsOneTextFile(testCase)
            pm = testCase.newManager();
            pm.addStep('normalizeLPF', 'input', 'green.dat');
            evalc('result = pm.executePipeline(''PrintSummary'', false);');
            report = PipelineRunReport.fromResult(result);
            file = fullfile(testCase.Root, 'report.txt');

            written = PipelineRunReport.exportText(report, file);

            testCase.verifyEqual(written, file);
            text = fileread(file);
            testCase.verifySubstring(text, 'umIT pipeline run report');
            testCase.verifySubstring(text, 'OUTCOME');
            testCase.verifySubstring(text, 'FOLDERS');
            testCase.verifySubstring(text, 'a_save');
            testCase.verifyError(@() PipelineRunReport.exportText(report, ...
                fullfile(testCase.Root, 'no_such_folder', 'r.txt')), ...
                'PipelineRunReport:exportText:CannotWrite');
        end

        function aPartialResultNeverThrows(testCase)
            for input = {[], struct(), struct('status', 'failed'), ...
                    struct('globalPipeLog', table()), 'text'}
                report = PipelineRunReport.fromResult(input{1});
                testCase.verifyEqual(height(report.folders), 0);
                testCase.verifyNotEmpty(report.headline);
                testCase.verifyNotEmpty(PipelineRunReport.toText(report));
            end
        end

        function syntheticResultGivesWarningsFilesAndCounts(testCase)
            log = table({'D:\x\f1'; 'D:\x\f2'; 'D:\x\f3'}, ...
                {'Completed'; 'Partially executed'; 'Skipped'}, ...
                {'No Errors'; 'Step failed: boom'; 'Rig mismatch'}, ...
                {'No Errors'; 'Step failed: boom\nfull detail'; 'Rig mismatch'}, ...
                'VariableNames', {'SaveFolder', 'Status', 'Messages_short', 'Messages_long'});
            warnings = table("D:\x\f1", "normalizeLPF_1", "baseline too small", ...
                'VariableNames', {'SaveFolder', 'StepTag', 'Message'});
            created = table("D:\x\f1", "out.dat", "D:\x\f1\out.dat", true, false, ...
                'VariableNames', {'SaveFolder', 'FileName', 'FilePath', 'FileExists', 'IsTemporary'});
            unsaved = table("D:\x\f2", "avg_1", "outData", ...
                'VariableNames', {'SaveFolder', 'StepTag', 'OutputName'});
            result = struct('status', "completed_with_errors", 'duration_s', 725, ...
                'globalPipeLog', log, 'stepWarnings', warnings, 'createdFiles', created, ...
                'unsavedFinalOutputs', unsaved);

            report = PipelineRunReport.fromResult(result);

            testCase.verifyEqual(report.folders.Status.', ["completed", "completed with errors", "skipped"]);
            testCase.verifyEqual(report.folders.HasError.', [false true false]);
            testCase.verifyEqual(report.folders.ShortMessage(1), "", '"No Errors" is no message');
            testCase.verifyEqual(report.folders.NWarnings.', [1 1 0]);
            testCase.verifyEqual(report.folders.NFiles.', [1 0 0]);
            testCase.verifyEqual(report.warnings.Step.', ["normalizeLPF_1", "avg_1"]);
            testCase.verifySubstring(report.warnings.Message(2), 'was reported but not saved');
            testCase.verifyEqual(report.counts.nWarnings, 2);
            testCase.verifyEqual(report.durationText, "12 min 5 s");
            testCase.verifyEqual(report.folders.StepsText(3), "skipped");
            testCase.verifyEqual(report.severity, 'warn');
        end

        function folderLabelsAreShortAndUnique(testCase)
            labels = PipelineRunReport.folderLabels({'D:\a\s1\x_save', 'D:\a\s2\x_save', 'D:\a\s2\y_save', 'E:\z\'});
            testCase.verifyEqual(labels.', ["s1/x_save", "s2/x_save", "y_save", "z"]);
            testCase.verifyEqual(PipelineRunReport.folderLabels({'D:\a\only_save'}), "only_save");
        end

        function durationAndOutcomeWording(testCase)
            testCase.verifyEqual(PipelineRunReport.formatDuration(45), "45 s");
            testCase.verifyEqual(PipelineRunReport.formatDuration(723), "12 min 3 s");
            testCase.verifyEqual(PipelineRunReport.formatDuration(3720), "1 h 2 min");
            testCase.verifyEqual(PipelineRunReport.formatDuration(NaN), "");

            [text, severity] = PipelineRunReport.outcomeInfo("completed_with_errors");
            testCase.verifyEqual({text, severity}, {'finished with errors', 'warn'});
            [text, severity] = PipelineRunReport.outcomeInfo('skipped');
            testCase.verifyEqual({text, severity}, {'nothing to run', 'neutral'});
            [text, severity] = PipelineRunReport.outcomeInfo('cancelled');
            testCase.verifyEqual({text, severity}, {'cancelled', 'neutral'});
        end
    end

    methods
        function pm = newManager(testCase)
            pm = PipelineManager(testCase.Folders, {'Missing'; 'Missing'}, testCase.ProjectRoot);
        end
    end
end
