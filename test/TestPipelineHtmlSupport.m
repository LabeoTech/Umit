classdef TestPipelineHtmlSupport < matlab.unittest.TestCase
    %TESTPIPELINEHTMLSUPPORT Data behind the PipelineManagerTool HTML panels.
    %
    %   PipelineRunMonitor turns progress events into folder and step status,
    %   pipelineHtmlTheme gives the panels the figure's colours, and
    %   pipelineNodeParameterRows lists a step's parameters for its hover card.

    methods (Test)
        function monitorTracksFoldersAndSteps(testCase)
            m = PipelineRunMonitor();
            m.begin({'D:\data\a_save', 'D:\data\b_save', 'D:\data\c_save', 'D:\data\d_save'});
            m.handleEvent(iEvt('runStarted', 'numFolders', 4));

            % Folder 1: both steps finish.
            m.handleEvent(iEvt('folderStarted', 'folderIndex', 1, 'saveFolder', 'D:\data\a_save'));
            m.handleEvent(iEvt('stepStarted', 'stepID', 10));
            m.handleEvent(iEvt('stepFinished', 'stepID', 10));
            m.handleEvent(iEvt('stepStarted', 'stepID', 11));
            m.handleEvent(iEvt('stepFinished', 'stepID', 11));
            m.handleEvent(iEvt('folderFinished', 'folderIndex', 1, 'status', 'completed'));

            % Folder 2 is skipped.
            m.handleEvent(iEvt('folderSkipped', 'folderIndex', 2, 'saveFolder', 'D:\data\b_save'));

            % Folder 3: the second step fails.
            m.handleEvent(iEvt('folderStarted', 'folderIndex', 3, 'saveFolder', 'D:\data\c_save'));
            m.handleEvent(iEvt('stepStarted', 'stepID', 10));
            m.handleEvent(iEvt('stepFinished', 'stepID', 10));
            m.handleEvent(iEvt('stepStarted', 'stepID', 11));
            m.handleEvent(iEvt('stepFailed', 'stepID', 11));
            m.handleEvent(iEvt('folderFinished', 'folderIndex', 3, 'status', 'failed'));

            % Folder 4 is running its first step.
            m.handleEvent(iEvt('folderStarted', 'folderIndex', 4, 'saveFolder', 'D:\data\d_save'));
            m.handleEvent(iEvt('stepStarted', 'stepID', 10));

            p = m.payload();
            testCase.verifyEqual({p.folders.status}, {'done', 'skipped', 'failed', 'running'});
            testCase.verifyEqual({p.folders.name}, {'a_save', 'b_save', 'c_save', 'd_save'});
            testCase.verifyEqual(p.counts.done, 1);
            testCase.verifyEqual(p.counts.skipped, 1);
            testCase.verifyEqual(p.counts.failed, 1);
            testCase.verifyEqual(p.counts.running, 1);
            testCase.verifyEqual(p.counts.waiting, 0);
            testCase.verifyEqual(p.currentFolderIndex, 4);
            testCase.verifyEqual(p.currentFolderName, 'd_save');
            testCase.verifyTrue(p.isActive);
            testCase.verifyFalse(p.isFinished);

            first = p.steps([p.steps.stepID] == 10);
            second = p.steps([p.steps.stepID] == 11);
            testCase.verifyEqual(first.done, 2);
            testCase.verifyTrue(first.running);
            testCase.verifyEqual({first.exceptions.status}, {'running'});
            testCase.verifyEqual({first.exceptions.name}, {'d_save'});
            testCase.verifyEqual(second.done, 1);
            testCase.verifyEqual(second.failed, 1);
            testCase.verifyFalse(second.running);
            testCase.verifyEqual({second.exceptions.name}, {'c_save'});
            testCase.verifyEqual({second.exceptions.status}, {'failed'});
        end

        function monitorFinishAndCancel(testCase)
            m = PipelineRunMonitor();
            m.begin({'a', 'b', 'c'});
            m.handleEvent(iEvt('folderStarted', 'folderIndex', 1, 'saveFolder', 'a'));
            m.handleEvent(iEvt('folderFinished', 'folderIndex', 1, 'status', 'completed'));
            m.handleEvent(iEvt('folderStarted', 'folderIndex', 2, 'saveFolder', 'b'));
            m.handleEvent(iEvt('runCancelled'));

            p = m.payload();
            testCase.verifyEqual({p.folders.status}, {'done', 'cancelled', 'waiting'});
            testCase.verifyFalse(p.isActive);
            testCase.verifyTrue(p.isFinished);

            m.handleEvent(iEvt('runStarted', 'numFolders', 3));
            testCase.verifyFalse(m.payload().isFinished, 'a new run clears the finished flag');
        end

        function monitorReportsHowTheRunEnded(testCase)
            m = PipelineRunMonitor();
            m.begin({'a'});
            testCase.verifyEqual(m.payload().outcome, '', 'no outcome while the run is going');

            cases = {'completed', 'completed'; 'completed_with_errors', 'completed_with_errors'; ...
                'failed', 'failed'; 'skipped', 'skipped'};
            for k = 1:size(cases, 1)
                m.begin({'a'});
                m.handleEvent(iEvt('runFinished', 'status', cases{k, 1}));
                testCase.verifyEqual(m.payload().outcome, cases{k, 2});
            end

            m.begin({'a'});
            m.handleEvent(iEvt('runFinished'));
            testCase.verifyEqual(m.payload().outcome, 'completed', 'a finish without a status is a completion');

            m.begin({'a', 'b'});
            m.handleEvent(iEvt('folderStarted', 'folderIndex', 1, 'saveFolder', 'a'));
            m.handleEvent(iEvt('runCancelled'));
            testCase.verifyEqual(m.payload().outcome, 'cancelled');

            m.begin({'a', 'b'});
            m.handleEvent(iEvt('folderStarted', 'folderIndex', 1, 'saveFolder', 'a'));
            m.handleEvent(iEvt('runFailed'));
            testCase.verifyEqual(m.payload().outcome, 'failed');
        end

        function monitorForgetsARunThatFailedBeforeAnyFolderStarted(testCase)
            m = PipelineRunMonitor();
            m.begin({'a', 'b'});
            m.handleEvent(iEvt('runFailed'));
            p = m.payload();
            testCase.verifyEqual(p.numFolders, 0);
            testCase.verifyFalse(p.isActive);
            testCase.verifyFalse(p.isFinished);

            m.begin({'a', 'b'});
            m.handleEvent(iEvt('folderStarted', 'folderIndex', 1, 'saveFolder', 'a'));
            m.handleEvent(iEvt('runFailed'));
            p = m.payload();
            testCase.verifyEqual(p.numFolders, 2, 'a run that got started keeps its status');
            testCase.verifyTrue(p.isFinished);
        end

        function monitorNamesFoldersFromEventsWhenNoListGiven(testCase)
            m = PipelineRunMonitor();
            m.handleEvent(iEvt('runStarted', 'numFolders', 3));
            p = m.payload();
            testCase.verifyEqual({p.folders.name}, {'Folder 1', 'Folder 2', 'Folder 3'});
            testCase.verifyEqual({p.folders.status}, {'waiting', 'waiting', 'waiting'});

            m.handleEvent(iEvt('folderStarted', 'folderIndex', 2, 'saveFolder', 'E:\x\second_save\'));
            p = m.payload();
            testCase.verifyEqual(p.folders(2).name, 'second_save');
        end

        function monitorStartsEmptyAndResets(testCase)
            m = PipelineRunMonitor();
            p = m.payload();
            testCase.verifyEmpty(p.folders);
            testCase.verifyEmpty(p.steps);
            testCase.verifyFalse(p.isActive);
            testCase.verifyEmpty(p.currentFolderIndex);

            m.begin({'a'});
            m.reset();
            testCase.verifyEmpty(m.payload().folders);
        end

        function monitorIgnoresMalformedEvents(testCase)
            m = PipelineRunMonitor();
            m.begin({'a'});
            m.handleEvent([]);
            m.handleEvent(struct('other', 1));
            m.handleEvent(iEvt('folderStarted'));
            m.handleEvent(iEvt('stepFinished'));
            testCase.verifyEqual(m.payload().folders.status, 'waiting');
        end

        function themeFollowsTheFigureMode(testCase)
            fig = uifigure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));

            lightTheme = pipelineHtmlTheme(fig);
            testCase.verifyEqual(lightTheme.mode, 'light', 'an unthemed figure counts as light');
            testCase.verifyEqual(lightTheme.background, '#f0f0f0');
            testCase.verifyEqual(lightTheme.surface, '#ffffff');

            setappdata(fig, 'UmitTheme', 'dark');
            darkTheme = pipelineHtmlTheme(fig);
            testCase.verifyEqual(darkTheme.mode, 'dark');
            testCase.verifyEqual(darkTheme.background, '#454545');
            testCase.verifyEqual(darkTheme.text, '#e6e6e6');
            testCase.verifyNotEqual(darkTheme.surface, darkTheme.background);

            for field = {'background', 'surface', 'text', 'textSecondary', 'border'}
                testCase.verifyMatches(darkTheme.(field{1}), '^#[0-9a-f]{6}$');
            end
        end

        function themeIgnoresAnInvalidMode(testCase)
            fig = uifigure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));
            setappdata(fig, 'UmitTheme', 'sepia');
            testCase.verifyEqual(pipelineHtmlTheme(fig).mode, 'light');
            testCase.verifyEqual(pipelineHtmlTheme([]).mode, 'light');
        end

        function parameterRowsMarkChangedValues(testCase)
            node = struct('info', struct('parameters', struct( ...
                'name', {'SignalCutoffHz', 'FilterOrder', 'Mode', 'Normalize', 'Bands'}, ...
                'default', {1, 4, 'fast', true, {'a'}}, ...
                'value', {3, 4, 'fast', false, {'a', 'b'}})));

            rows = pipelineNodeParameterRows(node);

            testCase.verifyEqual({rows.name}, {'SignalCutoffHz', 'FilterOrder', 'Mode', 'Normalize', 'Bands'});
            testCase.verifyEqual({rows.changed}, {true, false, false, true, true});
            testCase.verifyEqual(rows(1).value, '3');
            testCase.verifyEqual(rows(1).default, '1');
            testCase.verifyEqual(rows(3).value, 'fast');
            testCase.verifyEqual(rows(4).value, 'false');
            testCase.verifyEqual(rows(5).value, 'a, b');
        end

        function parameterRowsHandleMissingParameters(testCase)
            testCase.verifyEmpty(pipelineNodeParameterRows(struct()));
            testCase.verifyEmpty(pipelineNodeParameterRows(struct('info', struct('parameters', []))));
            testCase.verifyEmpty(pipelineNodeParameterRows([]));
        end

        function parameterRowsShortenLongValues(testCase)
            node = struct('info', struct('parameters', struct( ...
                'name', {'Path'}, 'default', {''}, 'value', {repmat('x', 1, 200)})));
            rows = pipelineNodeParameterRows(node);
            testCase.verifyLessThanOrEqual(numel(rows.value), 40);
            testCase.verifyTrue(rows.changed);
        end
    end
end

function evt = iEvt(type, varargin)
evt = struct('type', type, 'folderIndex', NaN, 'numFolders', NaN, ...
    'saveFolder', "", 'stepID', NaN, 'status', "");
for k = 1:2:numel(varargin)
    evt.(varargin{k}) = varargin{k + 1};
end
end
