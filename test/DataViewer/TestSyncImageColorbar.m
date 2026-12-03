classdef TestSyncImageColorbar < matlab.unittest.TestCase
%TESTSYNCIMAGECOLORBAR Colorbar helper of the DataViewer image axes.
%
%   Covers what a headless test can see: the colorbar tracks the axes CLim
%   and Colormap, hiding gives the axes its previous size back, and the
%   helper is idempotent. Overlap with the temporal profile and resize
%   behavior are checked by hand (see the task's manual checklist).

    properties
        Figure
        Axes
    end

    methods (TestClassSetup)
        function addRepositoryToPath(testCase)
            repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(repoRoot, 'GUI', 'DataViewer')));
        end
    end

    methods (TestMethodSetup)
        function createImageAxes(testCase)
            % Same structure as DataViewer: a uiaxes in a grid cell, Y ~= X.
            testCase.Figure = uifigure('Visible', 'off', ...
                'Position', [100 100 700 500]);
            testCase.addTeardown(@() delete(testCase.Figure));
            grid = uigridlayout(testCase.Figure, [1 1]);
            testCase.Axes = uiaxes(grid);
            imagesc(testCase.Axes, rand(60, 90));
            axis(testCase.Axes, 'image');
            testCase.Axes.YDir = 'reverse';
            testCase.Axes.CLim = [0.25 0.75];
            drawnow;
        end
    end

    methods (Test)
        function testShowCreatesColorbarAtTheRight(testCase)
            cb = syncImageColorbar(testCase.Axes, [], true);

            testCase.verifyTrue(isgraphics(cb, 'colorbar'));
            testCase.verifyEqual(cb.Location, 'eastoutside');
            testCase.verifyEqual(cb.Limits, [0.25 0.75], 'AbsTol', 1e-12);
        end

        function testLimitsFollowClimInDataUnits(testCase)
            % Large and small ranges: the colorbar never sees slider units.
            cb = syncImageColorbar(testCase.Axes, [], true);

            for clim = {[0 65000], [0.89 1.19], [-3 3]}
                testCase.Axes.CLim = clim{1};
                drawnow;
                testCase.verifyEqual(cb.Limits, clim{1}, 'AbsTol', 1e-9);
            end
        end

        function testColormapChangesKeepTheColorbarAttached(testCase)
            % MATLAB draws the colorbar with the colormap of its axes, so a
            % colormap or Invert change (applySelectedColormap) needs no call
            % to the helper. Only that the colorbar survives them is checked
            % here; the colors themselves are a manual check.
            cb = syncImageColorbar(testCase.Axes, [], true);
            maps = {gray(64), flipud(hot(128)), flipud(parula(256))};

            for iMap = 1:numel(maps)
                testCase.Axes.Colormap = maps{iMap};
                drawnow;
                testCase.verifyTrue(isgraphics(cb, 'colorbar'));
                testCase.verifyEqual(cb.Limits, testCase.Axes.CLim, ...
                    'AbsTol', 1e-12);
            end
        end

        function testSecondShowReusesTheColorbar(testCase)
            cb = syncImageColorbar(testCase.Axes, [], true);
            cb2 = syncImageColorbar(testCase.Axes, cb, true);

            testCase.verifyEqual(cb2, cb);
            testCase.verifyNumElements( ...
                findall(testCase.Figure, 'Type', 'colorbar'), 1);
        end

        function testHideDeletesAndRestoresAxesSize(testCase)
            before = testCase.Axes.InnerPosition;

            cb = syncImageColorbar(testCase.Axes, [], true);
            drawnow;
            testCase.verifyLessThan(testCase.Axes.InnerPosition(3), before(3));

            cb = syncImageColorbar(testCase.Axes, cb, false);
            drawnow;

            testCase.verifyEmpty(cb);
            testCase.verifyEmpty(findall(testCase.Figure, 'Type', 'colorbar'));
            testCase.verifyEqual(testCase.Axes.InnerPosition, before, ...
                'AbsTol', 1);
        end

        function testHideWithoutColorbarIsHarmless(testCase)
            cb = syncImageColorbar(testCase.Axes, [], false);
            testCase.verifyEmpty(cb);

            stale = syncImageColorbar(testCase.Axes, [], true);
            delete(stale);
            cb = syncImageColorbar(testCase.Axes, stale, false);
            testCase.verifyEmpty(cb);
        end

        function testStaleHandleIsReplacedWhenShown(testCase)
            stale = syncImageColorbar(testCase.Axes, [], true);
            delete(stale);

            cb = syncImageColorbar(testCase.Axes, stale, true);
            testCase.verifyTrue(isgraphics(cb, 'colorbar'));
            testCase.verifyNumElements( ...
                findall(testCase.Figure, 'Type', 'colorbar'), 1);
        end

        function testLabelIsSetAndKeptWhenOmitted(testCase)
            cb = syncImageColorbar(testCase.Axes, [], true, 'Label', 'dF/F (%)');
            testCase.verifyEqual(cb.Label.String, 'dF/F (%)');

            cb = syncImageColorbar(testCase.Axes, cb, true);
            testCase.verifyEqual(cb.Label.String, 'dF/F (%)');

            cb = syncImageColorbar(testCase.Axes, cb, true, 'Label', '');
            testCase.verifyEqual(cb.Label.String, 'dF/F (%)');
        end

        function testColorFollowsAxesRulerColor(testCase)
            cb = syncImageColorbar(testCase.Axes, [], true);

            testCase.Axes.XColor = [0.9 0.9 0.9];
            cb = syncImageColorbar(testCase.Axes, cb, true);
            testCase.verifyEqual(cb.Color, [0.9 0.9 0.9], 'AbsTol', 1e-12);

            testCase.Axes.XColor = [0.15 0.15 0.15];
            cb = syncImageColorbar(testCase.Axes, cb, true);
            testCase.verifyEqual(cb.Color, [0.15 0.15 0.15], 'AbsTol', 1e-12);
        end

        function testMovieExportUsesTheSameLimits(testCase)
            % buildMovieExportView hands ImageAxes.CLim to the movie, which
            % draws its colorbar with exactly those limits.
            cb = syncImageColorbar(testCase.Axes, [], true);
            testCase.Axes.CLim = [120 880];
            drawnow;

            testCase.verifyEqual(cb.Limits, testCase.Axes.CLim, 'AbsTol', 1e-9);
        end

        function testInvalidInputsError(testCase)
            testCase.verifyError(@() syncImageColorbar([], [], true), ...
                'MATLAB:InputParser:ArgumentFailedValidation');
            testCase.verifyError(@() syncImageColorbar(testCase.Axes, [], 'yes'), ...
                'MATLAB:InputParser:ArgumentFailedValidation');
        end
    end
end
