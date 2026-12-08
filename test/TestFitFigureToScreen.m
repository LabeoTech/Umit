classdef TestFitFigureToScreen < matlab.unittest.TestCase
%TESTFITFIGURETOSCREEN Window fitting for small or scaled monitors.
%
%   Monitors are passed explicitly, so the tests do not depend on the display
%   of the machine that runs them. 1536x960 is a 1920x1200 laptop screen at
%   125% scaling.

    properties
        Figures cell = {}
    end

    properties (Constant)
        Laptop = [1 1 1536 960]
    end

    methods (TestClassSetup)
        function addRepositoryToPath(testCase)
            repoRoot = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(repoRoot, 'subFunc')));
        end
    end

    methods (TestMethodTeardown)
        function deleteFigures(testCase)
            for idx = 1:numel(testCase.Figures)
                if isvalid(testCase.Figures{idx})
                    delete(testCase.Figures{idx});
                end
            end
            testCase.Figures = {};
        end
    end

    methods (Test)
        function testOversizedResizableWindowIsShrunkOntoTheScreen(testCase)
            figureHandle = testCase.newFigure([92 92 1400 900], 'on');
            uimenu(figureHandle, 'Text', 'File');

            position = fitFigureToScreen(figureHandle, ...
                'Monitors', testCase.Laptop);

            testCase.verifyEqual(position(3), 1400);
            testCase.verifyLessThan(position(4), 900);
            testCase.verifyTrue(testCase.fitsOnMonitor(position, ...
                testCase.Laptop, 40 + 22, 48));
            testCase.verifyEqual(figureHandle.Position, position);
        end

        function testWindowThatFitsIsLeftUntouched(testCase)
            figureHandle = testCase.newFigure([100 100 800 600], 'on');

            position = fitFigureToScreen(figureHandle, ...
                'Monitors', testCase.Laptop);

            testCase.verifyEqual(position, [100 100 800 600]);
        end

        function testShrinkNeverGoesBelowMinimumSize(testCase)
            figureHandle = testCase.newFigure([10 10 1400 900], 'on');

            position = fitFigureToScreen(figureHandle, ...
                'Monitors', [1 1 800 600], 'MinimumSize', [700 500]);

            testCase.verifyGreaterThanOrEqual(position(3), 700);
            testCase.verifyGreaterThanOrEqual(position(4), 500);
        end

        function testFixedSizeWindowIsMovedButNotResized(testCase)
            figureHandle = testCase.newFigure([100 100 580 900], 'off');

            position = fitFigureToScreen(figureHandle, ...
                'Monitors', testCase.Laptop);

            testCase.verifyEqual(position(3:4), [580 900]);
            testCase.verifyLessThanOrEqual(position(2) + position(4), ...
                testCase.Laptop(2) + testCase.Laptop(4) - 40);
        end

        function testWindowOffTheLeftAndBottomIsMovedBack(testCase)
            figureHandle = testCase.newFigure([-300 -200 600 400], 'on');

            position = fitFigureToScreen(figureHandle, ...
                'Monitors', testCase.Laptop);

            testCase.verifyGreaterThanOrEqual(position(1), 1);
            testCase.verifyGreaterThanOrEqual(position(2), 48);
        end

        function testWindowIsFittedToTheMonitorHoldingItsCentre(testCase)
            monitors = [1 1 1536 960; 1921 -479 2560 1440];
            figureHandle = testCase.newFigure([2300 -300 1200 1300], 'on');

            position = fitFigureToScreen(figureHandle, 'Monitors', monitors);

            testCase.verifyGreaterThanOrEqual(position(1), 1921);
            testCase.verifyLessThanOrEqual(position(1) + position(3), ...
                1921 + 2560);
            testCase.verifyTrue(testCase.fitsOnMonitor(position, ...
                monitors(2, :), 40, 48));
            % The window fits that monitor as it is: no shrink needed.
            testCase.verifyEqual(position(3:4), [1200 1300]);
        end

        function testPlacingOnACallerAtTheScreenCornerStaysOnTheMonitor(testCase)
            monitor = get(groot, 'MonitorPositions');
            monitor = monitor(1, :);
            caller = testCase.newFigure( ...
                [monitor(1) + monitor(3) - 100, ...
                 monitor(2) + monitor(4) - 100, 100 100], 'on');
            dialog = testCase.newFigure([100 100 580 300], 'off');

            placeAppInsideCaller(caller, dialog, 'center');

            position = dialog.Position;
            testCase.verifyEqual(position(3:4), [580 300]);
            testCase.verifyLessThanOrEqual(position(1) + position(3), ...
                monitor(1) + monitor(3));
            testCase.verifyLessThanOrEqual(position(2) + position(4), ...
                monitor(2) + monitor(4));
        end

        function testMaximizedWindowIsLeftAlone(testCase)
            figureHandle = testCase.newFigure([92 92 1400 900], 'on');
            originalPosition = figureHandle.Position;
            figureHandle.WindowState = 'maximized';
            testCase.addTeardown(@() set(figureHandle, ...
                'WindowState', 'normal'));

            fitFigureToScreen(figureHandle, 'Monitors', testCase.Laptop);

            testCase.verifyEqual(figureHandle.Position(3:4), ...
                originalPosition(3:4));
        end
    end

    methods (Access = private)
        function figureHandle = newFigure(testCase, position, resize)
            figureHandle = uifigure('Visible', 'off', ...
                'Position', position, 'Resize', resize);
            testCase.Figures{end+1} = figureHandle;
        end

        function tf = fitsOnMonitor(~, position, monitor, topAllowance, bottomAllowance)
            tf = position(1) >= monitor(1) && ...
                position(1) + position(3) <= monitor(1) + monitor(3) && ...
                position(2) >= monitor(2) + bottomAllowance && ...
                position(2) + position(4) <= monitor(2) + monitor(4) - topAllowance;
        end
    end
end
