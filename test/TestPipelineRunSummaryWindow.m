classdef TestPipelineRunSummaryWindow < matlab.unittest.TestCase
    %TESTPIPELINERUNSUMMARYWINDOW The reduced Pipeline Summary window.
    %
    %   pipelineRunSummaryWindow shows the folders of a run, and for the selected
    %   folder its steps, error (short and full), warnings and created files. The
    %   result used here is built by hand: three folders, one completed, one that
    %   ran partly and failed, one skipped.

    properties
        Result struct
        Fig
    end

    methods (TestMethodSetup)
        function buildResult(testCase)
            paths = ["D:\x\f1_save"; "D:\x\f2_save"; "D:\x\f3_save"];
            log = table(cellstr(paths), {'Completed'; 'Partially executed'; 'Skipped'}, ...
                {'No Errors'; 'normalizeLPF_1: boom'; 'Rig mismatch'}, ...
                {'No Errors'; sprintf('normalizeLPF_1: boom\nline two of the full message'); 'Rig mismatch'}, ...
                'VariableNames', {'SaveFolder', 'Status', 'Messages_short', 'Messages_long'});
            stepLog = table( ...
                {'getEvents_1'; 'normalizeLPF_1'; 'getEvents_1'; 'normalizeLPF_1'}, ...
                {'getEvents'; 'normalizeLPF'; 'getEvents'; 'normalizeLPF'}, ...
                {'executed'; 'executed'; 'executed'; 'failed'}, ...
                {'No Errors'; 'No Errors'; 'No Errors'; 'boom'}, ...
                {'No Errors'; 'No Errors'; 'No Errors'; 'boom: full'}, ...
                [1; 1; 2; 2], string(paths([1 1 2 2])), ...
                'VariableNames', {'NodeTag', 'FunctionName', 'Status', 'Messages_short', ...
                'Messages', 'FolderIndex', 'SaveFolder'});
            warnings = table(paths(1), "getEvents_1", "ten events found", ...
                'VariableNames', {'SaveFolder', 'StepTag', 'Message'});
            created = table(paths(1), "events.mat", paths(1) + "\events.mat", true, false, ...
                'VariableNames', {'SaveFolder', 'FileName', 'FilePath', 'FileExists', 'IsTemporary'});
            testCase.Result = struct('status', "completed_with_errors", 'duration_s', 83, ...
                'globalPipeLog', log, 'saveFolders', paths, 'stepLog', stepLog, ...
                'stepWarnings', warnings, 'createdFiles', created);
        end
    end

    methods (Test)
        function showsTheFoldersAndOpensOnTheFolderWithTheError(testCase)
            ui = testCase.openWindow();

            data = ui.FolderTable.Data;
            testCase.verifyEqual(height(data), 3);
            testCase.verifyEqual(string(data.Folder).', ["f1_save", "f2_save", "f3_save"]);
            testCase.verifyEqual(string(data.Status).', ["completed", "with errors", "skipped"]);
            testCase.verifyMatches(ui.TitleLabel.Text, 'finished with errors');
            testCase.verifyMatches(ui.FolderTitle.Text, '^f2_save');
            testCase.verifyEqual(ui.ErrorArea.Value, {'normalizeLPF_1: boom'});
        end

        function theShortMessageCanBeSwappedForTheFullOne(testCase)
            ui = testCase.openWindow();

            testCase.verifyEqual(char(ui.FullButton.Enable), 'on');
            ui.FullButton.ButtonPushedFcn(ui.FullButton, []);
            testCase.verifyEqual(ui.ErrorArea.Value, {'normalizeLPF_1: boom'; 'line two of the full message'});
            testCase.verifyEqual(ui.FullButton.Text, 'Show short message');

            ui.FullButton.ButtonPushedFcn(ui.FullButton, []);
            testCase.verifyEqual(ui.ErrorArea.Value, {'normalizeLPF_1: boom'});
            testCase.verifyEqual(ui.FullButton.Text, 'Show full message');
        end

        function aFolderShowsItsStepsWarningsAndFiles(testCase)
            ui = testCase.openWindow();

            ui.SelectFolder(1);
            steps = ui.StepsTable.Data;
            testCase.verifyEqual(string(steps.Step).', ["getEvents_1", "normalizeLPF_1"]);
            testCase.verifyEqual(string(steps.Result).', ["Run", "Run"]);
            testCase.verifyEqual(ui.ErrorArea.Value, {'No errors in this folder.'});
            testCase.verifyEqual(char(ui.FullButton.Enable), 'off');
            testCase.verifyEqual(char(ui.CopyButton.Enable), 'off');
            testCase.verifyEqual(ui.WarningArea.Value, {'getEvents_1: ten events found'});
            testCase.verifyEqual(ui.FilesArea.Value, {'events.mat'});

            ui.SelectFolder(2);
            steps = ui.StepsTable.Data;
            testCase.verifyEqual(string(steps.Result).', ["Run", "Failed"]);
            testCase.verifyEqual(ui.WarningArea.Value, {'None'});
            testCase.verifyEqual(ui.FilesArea.Value, {'None'});
        end

        function theFilterKeepsOnlyFoldersWithIssues(testCase)
            ui = testCase.openWindow();

            ui.OnlyIssues.Value = true;
            ui.OnlyIssues.ValueChangedFcn(ui.OnlyIssues, []);

            data = ui.FolderTable.Data;
            % f1 has a warning, f2 an error, f3 a skip with a reason: all three have an issue
            testCase.verifyEqual(height(data), 3);

            % Without the warning and the skip message only the failed folder is one.
            result = testCase.Result;
            result.stepWarnings = result.stepWarnings([], :);
            result.globalPipeLog.Messages_short{3} = 'No Errors';
            result.globalPipeLog.Messages_long{3} = 'No Errors';
            testCase.closeWindow();
            ui = testCase.openWindow(result);
            ui.OnlyIssues.Value = true;
            ui.OnlyIssues.ValueChangedFcn(ui.OnlyIssues, []);
            testCase.verifyEqual(string(ui.FolderTable.Data.Folder).', "f2_save");
        end

        function closeCallsTheGivenFunction(testCase)
            closed = false;
            ui = testCase.openWindow(testCase.Result, @() setClosed());
            ui.TitleLabel.Parent.Parent.Parent.Children;   % the window is built
            btn = findall(testCase.Fig, 'Type', 'uibutton', 'Text', 'Close');
            btn.ButtonPushedFcn(btn, []);
            testCase.verifyTrue(closed);

            function setClosed()
                closed = true;
            end
        end

        function exportWritesTheReport(testCase)
            ui = testCase.openWindow();
            file = [tempname '.txt'];
            testCase.addTeardown(@() delete(file));

            ui.ExportTo(file);

            text = fileread(file);
            testCase.verifySubstring(text, 'line two of the full message');
            testCase.verifySubstring(text, '[COMPLETED WITH ERRORS] f2_save');
        end

        function anEmptyResultStillOpens(testCase)
            ui = testCase.openWindow([]);
            testCase.verifyEqual(height(ui.FolderTable.Data), 0);
            testCase.verifyEqual(ui.FolderTitle.Text, 'No folder');
        end
    end

    methods
        function ui = openWindow(testCase, result, closeFcn)
            if nargin < 2
                result = testCase.Result;
            end
            if nargin < 3
                closeFcn = [];
            end
            testCase.Fig = pipelineRunSummaryWindow(result, 'Visible', 'off', 'Modal', false, ...
                'CloseFcn', closeFcn);
            testCase.addTeardown(@() testCase.closeWindow());
            ui = testCase.Fig.UserData;
        end

        function closeWindow(testCase)
            if ~isempty(testCase.Fig) && isvalid(testCase.Fig)
                delete(testCase.Fig);
            end
        end
    end
end
