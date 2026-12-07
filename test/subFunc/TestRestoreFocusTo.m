classdef TestRestoreFocusTo < matlab.unittest.TestCase
    %TESTRESTOREFOCUSTO restoreFocusTo must be safe to call from any cleanup path.
    %
    %   It is called after dialogs, pickers and child tools, often on error and cancel
    %   paths, so it must never throw whatever it is given. Real focus transfer needs a
    %   visible desktop window and is checked manually in the apps.

    methods (Test)
        function emptyTargetIsIgnored(testCase)
            testCase.verifyWarningFree(@() restoreFocusTo());
            testCase.verifyWarningFree(@() restoreFocusTo([]));
        end

        function nonFigureTargetsAreIgnored(testCase)
            testCase.verifyWarningFree(@() restoreFocusTo(struct('UIFigure', [])));
            testCase.verifyWarningFree(@() restoreFocusTo('not a figure'));
            testCase.verifyWarningFree(@() restoreFocusTo(42));
        end

        function deletedFigureIsIgnored(testCase)
            fig = figure('Visible', 'off');
            delete(fig);
            testCase.verifyWarningFree(@() restoreFocusTo(fig));
        end

        function hiddenFigureIsNotShown(testCase)
            fig = figure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));

            restoreFocusTo(fig);

            testCase.verifyEqual(char(fig.Visible), 'off');
        end
    end
end
