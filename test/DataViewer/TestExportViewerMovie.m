classdef TestExportViewerMovie < matlab.unittest.TestCase
%TESTEXPORTVIEWERMOVIE Contracts of the DataViewer File > Export > to mp4 backend.
%
%   Tiny non-square fixtures (24 x 40 px, 6 frames) and a 320 x 180 movie keep
%   the class fast. Layout and appearance, the options dialog and the menu
%   callback are manual checks (task_dataviewer_export_mp4).

    properties
        RepoRoot
    end

    properties (Constant)
        Ny = 24
        Nx = 40
        Nt = 6
        Rate = 10
    end

    methods (TestClassSetup)
        function addRepositoryToPath(testCase)
            testCase.RepoRoot = fileparts(fileparts( ...
                fileparts(mfilename('fullpath'))));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture({ ...
                testCase.RepoRoot
                fullfile(testCase.RepoRoot, 'GUI')
                fullfile(testCase.RepoRoot, 'GUI', 'DataViewer')
                fullfile(testCase.RepoRoot, 'subFunc')}));
        end
    end

    methods (Test)
        function testPlotDataReadsVisibleTracesAndEventBands(testCase)
            fig = figure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));
            ax = axes(fig);
            hold(ax, 'on');
            t = 0:0.1:1;
            band = patch(ax, [0.2 0.5 0.5 0.2], [0 0 1 1], [0 1 1], ...
                'DisplayName', 'Visual');
            sem = patch(ax, [0 1 1 0], [0 0 1 1], [0.5 0.5 0.5]);
            lineA = plot(ax, t, sin(t), 'Color', [1 0 0], 'DisplayName', 'ROI_1');
            lineB = plot(ax, t(1:2:end), cos(t(1:2:end)), 'Color', [0 0 1]);
            plot(ax, t, t, 'Visible', 'off');                 % hidden: skipped
            timeBar = plot(ax, [0.3 0.3], [0 1]);              % two points: skipped

            data = collectViewerPlotData(ax, 'Exclude', timeBar, ...
                'EventPatches', band, 'Labels', {lineB, 'Pixel (3,4)'});

            testCase.verifySize(data.Traces, [2, numel(t)]);
            testCase.verifyEqual(data.TraceTime, t);
            testCase.verifyEqual(data.Traces(1, :), sin(t), 'AbsTol', 1e-12);
            % The shorter trace is interpolated onto the first trace's time.
            testCase.verifyEqual(data.Traces(2, 1:2:end), cos(t(1:2:end)), 'AbsTol', 1e-12);
            testCase.verifyEqual(data.TraceNames, {'ROI_1', 'Pixel (3,4)'});
            testCase.verifyEqual(data.TraceColors, [1 0 0; 0 0 1]);
            testCase.verifyEqual(data.EventWindows, [0.2 0.5], 'AbsTol', 1e-12);
            testCase.verifyEqual(data.EventLabel, 'Visual');
            testCase.verifyNotEmpty(sem);
            testCase.verifyNotEmpty(lineA);
        end

        function testPlotDataReadsUIAxesAndPrimitiveLines(testCase)
            % DataViewer's PlotAxes is a UIAxes; its traces may be line()
            % primitives as well as plot() lines.
            fig = uifigure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));
            ax = uiaxes(fig);
            hold(ax, 'on');
            t = 0:0.1:1;
            plot(ax, t, t.^2, 'Color', [0 0.5 0], 'DisplayName', 'plotted');
            line(ax, t, 2 * t, 'Color', [0.5 0 0.5], 'DisplayName', 'primitive');
            % DataViewer creates its crosshair and ROI trace lines this way:
            % they are missing from ax.Children.
            plot(ax, t, 3 * t, 'Color', [0 0 1], 'HandleVisibility', 'off', ...
                'DisplayName', 'hidden handle');
            band = patch(ax, [0.1 0.4 0.4 0.1], [0 0 1 1], [0 1 1], 'DisplayName', 'Visual');

            data = collectViewerPlotData(ax, 'EventPatches', band);

            testCase.verifySize(data.Traces, [3, numel(t)]);
            testCase.verifyEqual(data.TraceNames, {'plotted', 'primitive', 'hidden handle'});
            testCase.verifyEqual(data.Traces(2, :), 2 * t, 'AbsTol', 1e-12);
            testCase.verifyEqual(data.Traces(3, :), 3 * t, 'AbsTol', 1e-12);
            testCase.verifyEqual(data.EventWindows, [0.1 0.4], 'AbsTol', 1e-12);
        end

        function testPlotDataIsEmptyWithoutTraces(testCase)
            fig = figure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));
            data = collectViewerPlotData(axes(fig));
            testCase.verifyEmpty(data.Traces);
            testCase.verifyEmpty(data.EventWindows);
        end

        function testRoiOutlinesSkipHiddenAndFollowPixelEdges(testCase)
            visibleMask = false(testCase.Ny, testCase.Nx);
            visibleMask(5:10, 8:20) = true;                    % 6 rows x 13 cols
            hiddenMask = false(testCase.Ny, testCase.Nx);
            hiddenMask(15:20, 25:30) = true;
            roiList = struct( ...
                'mask', {visibleMask, hiddenMask}, ...
                'color', {[1 0 0], [0 0 1]}, ...
                'runtime', {struct('visible', true), struct('visible', false)});

            [outlines, colors] = collectViewerROIOutlines(roiList);

            testCase.verifyNumElements(outlines, 1);
            testCase.verifyEqual(colors, [1 0 0]);
            xy = outlines{1};
            % Pixel edges are 7.5..20.5 (x) and 4.5..10.5 (y), within 1/8 px.
            testCase.verifyEqual([min(xy(:, 1)), max(xy(:, 1))], [7.5 20.5], 'AbsTol', 0.126);
            testCase.verifyEqual([min(xy(:, 2)), max(xy(:, 2))], [4.5 10.5], 'AbsTol', 0.126);
        end

        function testMovieKeepsAFixedRateAndDropsFramesAtHigherSpeed(testCase)
            folder = testCase.newFolder();
            outFile = fullfile(folder, 'plain');               % extension is added
            result = exportViewerMovie(outFile, testCase.frames(), ...
                'SourceFrameRate', testCase.Rate, 'PlaybackSpeed', 2, ...
                'Resolution', [320 180], 'FileLabel', 'fixture.dat');

            % 6 frames at 10 Hz and 2x, file rate 10 fps: every other frame.
            testCase.verifyEqual(result.File, [outFile '.mp4']);
            testCase.verifyEqual(result.FramesWritten, 3);
            testCase.verifyEqual(result.FramesRendered, 3);
            testCase.verifyEqual(result.FrameRate, testCase.Rate);
            testCase.verifyFalse(result.Cancelled);
            testCase.verifyEqual(result.FrameSize, [180 320]);
            reader = VideoReader(result.File);
            testCase.verifyEqual(reader.FrameRate, testCase.Rate, 'AbsTol', 1e-6);
            testCase.verifyEqual([reader.Height, reader.Width], [180 320]);
            testCase.verifyEqual(reader.NumFrames, 3);
        end

        function testSlowMotionRepeatsFramesWithoutRerendering(testCase)
            folder = testCase.newFolder();
            result = exportViewerMovie(fullfile(folder, 'slow.mp4'), testCase.frames(), ...
                'SourceFrameRate', testCase.Rate, 'PlaybackSpeed', 0.5, ...
                'Resolution', [320 180]);

            % 0.5x: each of the 6 frames is shown twice at the same file rate.
            testCase.verifyEqual(result.FramesWritten, 12);
            testCase.verifyEqual(result.FramesRendered, 6);
            testCase.verifyEqual(result.FrameRate, testCase.Rate);
            testCase.verifyEqual(VideoReader(result.File).NumFrames, 12);
        end

        function testFramePlanFollowsThePlaybackRule(testCase)
            % 2x of 6 frames at 10 Hz, 10 fps file.
            plan = planViewerMovieFrames(6, 10, 2);
            testCase.verifyEqual(plan.Positions, [1 3 5]);
            testCase.verifyEqual(plan.OutputFrameRate, 10);
            testCase.verifyEqual(plan.DurationSeconds, 0.3, 'AbsTol', 1e-12);

            % 1x keeps every frame.
            testCase.verifyEqual(planViewerMovieFrames(6, 10, 1).Positions, 1:6);

            % 4x of 8 frames at 20 Hz (80 data frames/s into a 20 fps file).
            testCase.verifyEqual(planViewerMovieFrames(8, 20, 4).Positions, [1 5]);

            % 0.5x repeats each frame; the file rate does not change.
            slow = planViewerMovieFrames(8, 20, 0.5);
            testCase.verifyEqual(slow.Positions, repelem(1:8, 2));
            testCase.verifyEqual(slow.OutputFrameRate, 20);
            testCase.verifyEqual(slow.NumRendered, 8);

            % Fast data: the file rate is capped at 30 fps, frames are dropped.
            fast = planViewerMovieFrames(30, 100, 1);
            testCase.verifyEqual(fast.OutputFrameRate, 30);
            testCase.verifyEqual(fast.Positions, [1 4 7 11 14 17 21 24 27]);

            % No frame rate: DataViewer plays at 10 fps.
            unknown = planViewerMovieFrames(4, NaN, 1);
            testCase.verifyFalse(unknown.SourceRateKnown);
            testCase.verifyEqual(unknown.OutputFrameRate, 10);
            testCase.verifyEqual(unknown.Positions, 1:4);

            % An explicit file rate wins.
            testCase.verifyEqual(planViewerMovieFrames(6, 10, 1, 25).OutputFrameRate, 25);
        end

        function testSlidingWindowKeepsTheCursorCentered(testCase)
            folder = testCase.newFolder();
            % The progress callback runs after frame 5 and after the last frame
            % while the hidden figure still exists; the last call wins, so the
            % captured state is frame 6, t = 0.5 s.
            store = containers.Map();

            exportViewerMovie(fullfile(folder, 'window.mp4'), testCase.frames(), ...
                'SourceFrameRate', testCase.Rate, 'Resolution', [320 180], ...
                'Traces', [sin(0:0.1:1.1); cos(0:0.1:1.1)], ...
                'TraceTime', 0:0.1:1.1, 'TraceWindow', 0.6, ...
                'ProgressFcn', @(fraction) captureTraceAxes(store));

            testCase.verifyTrue(isKey(store, 'xlim'));
            testCase.verifyEqual(store('cursor'), 0.5, 'AbsTol', 1e-12);
            testCase.verifyEqual(store('xlim'), [0.2 0.8], 'AbsTol', 1e-12);   % 0.5 +/- 0.3
        end

        function testXTicksKeepTheirCountAndSpacingWhileTheWindowSlides(testCase)
            % Automatic ticks are chosen again for every new XLim, so the number
            % of ticks used to change from frame to frame.
            folder = testCase.newFolder();
            frames = repmat(testCase.frames(), 1, 1, 3);       % 18 frames at 10 Hz
            store = containers.Map();
            time = 0:0.1:1.7;

            exportViewerMovie(fullfile(folder, 'ticks.mp4'), frames, ...
                'SourceFrameRate', testCase.Rate, 'Resolution', [320 180], ...
                'Traces', [sin(time); cos(time)], 'TraceTime', time, ...
                'TraceWindow', 0.6, 'ProgressFcn', @(fraction) captureTraceAxes(store));

            calls = store('calls');                            % frames 5, 10, 15, 18
            testCase.verifyGreaterThanOrEqual(numel(calls), 4);
            for iCall = 1:numel(calls)
                ticks = calls{iCall}.ticks;
                testCase.verifyNumElements(ticks, 7);
                testCase.verifyEqual(diff(ticks), repmat(0.1, 1, 6), 'AbsTol', 1e-9);
                testCase.verifyGreaterThanOrEqual(ticks(1), calls{iCall}.xlim(1) - 1e-9);
                testCase.verifyLessThanOrEqual(ticks(end), calls{iCall}.xlim(2) + 1e-9);
                % One fixed number of decimals, so the label width does not jump.
                labels = calls{iCall}.labels;
                testCase.verifyTrue(all(cellfun(@(c) numel(c) - find(c == '.') == 1, labels)));
            end
        end

        function testCancelKeepsPartialFile(testCase)
            folder = testCase.newFolder();
            result = exportViewerMovie(fullfile(folder, 'cancel.mp4'), testCase.frames(), ...
                'SourceFrameRate', testCase.Rate, 'Resolution', [320 180], ...
                'ProgressFcn', @(fraction) true);

            testCase.verifyTrue(result.Cancelled);
            testCase.verifyLessThan(result.FramesWritten, testCase.Nt);
            testCase.verifyTrue(isfile(result.File));
        end

        function testFromViewMapsOptionsToTheMovie(testCase)
            folder = testCase.newFolder();
            view = testCase.makeView();
            opts = testCase.makeOptions(folder);

            result = exportViewerMovieFromView(view, opts);

            testCase.verifyEqual(result.File, fullfile(folder, 'view.mp4'));
            % Frames 2..5 (4 frames) at 2x: 2 movie frames; the file rate stays 10 fps.
            testCase.verifyEqual(result.FramesWritten, 2);
            testCase.verifyEqual(result.FrameRate, testCase.Rate, 'AbsTol', 1e-6);
            reader = VideoReader(result.File);
            testCase.verifyEqual(reader.NumFrames, 2);
            testCase.verifyEqual([reader.Height, reader.Width], [180 320]);
        end

        function testFromViewRejectsBadOptions(testCase)
            folder = testCase.newFolder();
            view = testCase.makeView();
            base = testCase.makeOptions(folder);

            bad = base;
            bad.FirstFrame = 5;
            bad.LastFrame = 2;
            testCase.verifyError(@() exportViewerMovieFromView(view, bad), ...
                'Umitoolbox:ExportViewerMovie:badFrameRange');

            bad = base;
            bad.Multiplier = 0;
            testCase.verifyError(@() exportViewerMovieFromView(view, bad), ...
                'Umitoolbox:ExportViewerMovie:badMultiplier');

            bad = base;
            bad.Folder = fullfile(folder, 'missing');
            testCase.verifyError(@() exportViewerMovieFromView(view, bad), ...
                'Umitoolbox:ExportViewerMovie:missingFolder');

            bad = base;
            bad.FileName = 'a:b';
            testCase.verifyError(@() exportViewerMovieFromView(view, bad), ...
                'Umitoolbox:ExportViewerMovie:badFileName');
        end

        function testInteractiveRunnerReportsInsteadOfThrowing(testCase)
            folder = testCase.newFolder();
            view = testCase.makeView();

            good = exportViewerMovieInteractive(view, [], ...
                'Interactive', false, 'Options', testCase.makeOptions(folder));
            testCase.verifyTrue(good.Success);
            testCase.verifyTrue(isfile(good.File));

            badOptions = testCase.makeOptions(fullfile(folder, 'missing'));
            failed = exportViewerMovieInteractive(view, [], ...
                'Interactive', false, 'Options', badOptions);
            testCase.verifyFalse(failed.Success);
            testCase.verifyEqual(failed.Severity, 'error');
            testCase.verifySubstring(failed.Message, 'does not exist');
        end

        function testPromptDefaultsCoverTheWholeRecording(testCase)
            view = testCase.makeView();

            % The multiplier starts at the viewer's current playback speed.
            fromViewer = promptExportMovie([], view, 'Interactive', false);
            testCase.verifyEqual(fromViewer.Multiplier, 2);
            testCase.verifyEqual(fromViewer.Folder, char(view.DefaultFolder));

            opts = promptExportMovie([], view, 'Interactive', false, ...
                'Defaults', struct('Multiplier', 4));

            testCase.verifyEqual(opts.Multiplier, 4);
            testCase.verifyEqual(opts.WindowSeconds, 20);
            testCase.verifyEqual(opts.FirstFrame, 1);
            testCase.verifyEqual(opts.LastFrame, testCase.Nt);
            testCase.verifyEqual(opts.Resolution, [1920 1080]);
            testCase.verifyTrue(opts.IncludeTraces);
        end
    end

    methods (Access = private)
        function frames = frames(testCase)
            % Non-square frames with a moving bright column.
            frames = zeros(testCase.Ny, testCase.Nx, testCase.Nt, 'single');
            for k = 1:testCase.Nt
                frames(:, 2 + 5 * k, k) = 1;
            end
        end

        function folder = newFolder(testCase)
            fixture = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = fixture.Folder;
        end

        function view = makeView(testCase)
            fig = figure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));
            ax = axes(fig);
            hold(ax, 'on');
            t = (0:testCase.Nt - 1) / testCase.Rate;
            plot(ax, t, rand(1, testCase.Nt), 'Color', [1 0 0], 'DisplayName', 'ROI_1');
            timeBar = plot(ax, [0.2 0.2], [0 1]);
            patch(ax, [0.1 0.3 0.3 0.1], [0 0 1 1], [0 1 1], 'DisplayName', 'Visual');
            eventPatch = findall(ax, 'Type', 'Patch');

            mask = false(testCase.Ny, testCase.Nx);
            mask(4:9, 6:15) = true;
            frames = testCase.frames();
            view = struct( ...
                'FrameFcn', @(k) frames(:, :, k), ...
                'NumFrames', testCase.Nt, ...
                'Time', t, ...
                'SourceFrameRate', testCase.Rate, ...
                'Colormap', gray(64), ...
                'CLim', [0 1], ...
                'ROIList', struct('mask', mask, 'color', [1 0 0], ...
                    'runtime', struct('visible', true)), ...
                'Crosshair', [10 5], ...
                'ShowCrosshair', true, ...
                'PlotAxes', ax, ...
                'TraceYLim', [0 1], ...
                'ExcludeHandles', timeBar, ...
                'EventPatches', eventPatch, ...
                'LabelOverrides', {{}}, ...
                'FileLabel', 'fixture.dat', ...
                'ColorbarLabel', '', ...
                'SpeedItems', {{'0.25x', '0.5x', '1x', '2x', '4x'}}, ...
                'SpeedValue', '2x', ...
                'DefaultFolder', tempdir, ...
                'DefaultName', 'fixture_movie');
        end

        function opts = makeOptions(~, folder)
            opts = struct( ...
                'Folder', folder, ...
                'FileName', 'view', ...
                'Multiplier', 2, ...
                'WindowSeconds', 0.3, ...
                'Resolution', [320 180], ...
                'Quality', 50, ...
                'FirstFrame', 2, ...
                'LastFrame', 5, ...
                'IncludeTraces', true);
        end
    end
end

function cancel = captureTraceAxes(store)
%CAPTURETRACEAXES Record the trace axes state of the live figure on each call.
%
%   store('xlim') and store('cursor') hold the last call; store('calls') holds
%   one struct (xlim, cursor, ticks, labels) per call.

    axesList = findall(groot, 'Type', 'axes');
    for iAx = 1:numel(axesList)
        if strcmp(axesList(iAx).Title.String, 'Temporal Profile')
            cursorLine = findall(axesList(iAx), 'Type', 'constantline');
            store('xlim') = axesList(iAx).XLim;
            store('cursor') = cursorLine(1).Value;
            calls = {};
            if isKey(store, 'calls')
                calls = store('calls');
            end
            calls{end + 1} = struct('xlim', axesList(iAx).XLim, ...
                'cursor', cursorLine(1).Value, 'ticks', axesList(iAx).XTick, ...
                'labels', {axesList(iAx).XTickLabel}); %#ok<AGROW>
            store('calls') = calls;
        end
    end
    cancel = false;
end
