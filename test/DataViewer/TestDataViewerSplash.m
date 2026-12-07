classdef TestDataViewerSplash < matlab.unittest.TestCase
%TESTDATAVIEWERSPLASH Start-up splash window of DataViewer.
%
%   The splash is created hidden so the tests do not flash a window.

    methods (TestClassSetup)
        function addRepositoryToPath(testCase)
            repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(repoRoot, 'GUI', 'DataViewer')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(repoRoot, 'subFunc')));
        end
    end

    methods (Test)
        function opensAndCloses(testCase)
            splash = DataViewerSplash('Loading...', 'Visible', false);
            testCase.addTeardown(@() delete(splash));

            testCase.verifyTrue(splash.isOpen());
            splash.close();
            testCase.verifyFalse(splash.isOpen());
        end

        function setMessageKeepsWindowOpen(testCase)
            splash = DataViewerSplash('First', 'Visible', false);
            testCase.addTeardown(@() delete(splash));

            splash.setMessage('Second');
            testCase.verifyTrue(splash.isOpen());
        end

        function messageAfterCloseIsNoOp(testCase)
            splash = DataViewerSplash('First', 'Visible', false);
            testCase.addTeardown(@() delete(splash));
            splash.close();

            testCase.verifyWarningFree(@() splash.setMessage('Late'));
        end

        function closeTwiceIsSafe(testCase)
            splash = DataViewerSplash('First', 'Visible', false);
            testCase.addTeardown(@() delete(splash));
            splash.close();

            testCase.verifyWarningFree(@() splash.close());
        end

        function userCloseRequestIsIgnored(testCase)
            splash = DataViewerSplash('First', 'Visible', false);
            testCase.addTeardown(@() delete(splash));

            figures = findall(groot, 'Type', 'figure', 'Name', 'DataViewer');
            testCase.assumeNotEmpty(figures);
            close(figures(1));

            testCase.verifyTrue(splash.isOpen());
        end

        function deleteLeavesNoFigureBehind(testCase)
            before = numel(findall(groot, 'Type', 'figure'));
            splash = DataViewerSplash('First', 'Visible', false);
            delete(splash);

            testCase.verifyEqual(numel(findall(groot, 'Type', 'figure')), before);
        end
    end
end
