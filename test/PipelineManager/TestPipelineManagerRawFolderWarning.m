classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerRawFolderWarning < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERRAWFOLDERWARNING Warning raised for unusable RawFolder entries.
    %
    %   "Missing" is the deliberate "no RawFolder" marker, so it must not warn. A real
    %   path that is not on disk must warn once, naming its SaveFolder and the path.

    properties
        ProjectRoot char
        Folders cell
        RawFolder char
        GoneFolder char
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
            for iFolder = 1:3
                folder = fullfile(fixture.Folder, sprintf('SaveFolder%d', iFolder));
                mkdir(folder);
                testCase.Folders{iFolder} = folder;
            end
            testCase.RawFolder = fullfile(fixture.Folder, 'Raw1');
            mkdir(testCase.RawFolder);
            testCase.GoneFolder = fullfile(fixture.Folder, 'RawGone');
        end
    end

    methods (Test)
        function missingMarkerDoesNotWarn(testCase)
            testCase.verifyWarningFree(@() PipelineManager(testCase.Folders, ...
                {testCase.RawFolder, 'Missing', 'Missing'}, testCase.ProjectRoot));
        end

        function missingMarkerStaysMissing(testCase)
            pm = PipelineManager(testCase.Folders, ...
                {testCase.RawFolder, 'Missing', 'MISSING'}, testCase.ProjectRoot);
            testCase.verifyEqual(pm.RawFolderList{2}, 'Missing');
            testCase.verifyEqual(pm.RawFolderList{3}, 'Missing');
            testCase.verifyTrue(isfolder(pm.RawFolderList{1}));
        end

        function absentPathWarnsWithSaveFolderAndPath(testCase)
            lastwarn('');
            pm = PipelineManager(testCase.Folders, ...
                {testCase.RawFolder, testCase.GoneFolder, 'Missing'}, testCase.ProjectRoot);
            [msg, id] = lastwarn;
            testCase.verifyEqual(id, 'Umitoolbox:PipelineManager:invalidRawFolder');
            testCase.verifySubstring(msg, testCase.Folders{2});
            testCase.verifySubstring(msg, testCase.GoneFolder);
            testCase.verifyEqual(pm.RawFolderList{2}, 'Missing');
        end

        function onlyRealProblemsAreCounted(testCase)
            lastwarn('');
            PipelineManager(testCase.Folders, ...
                {testCase.GoneFolder, 'Missing', 'Missing'}, testCase.ProjectRoot);
            msg = lastwarn;
            testCase.verifySubstring(msg, '1 SaveFolder(s)');
            testCase.verifyEmpty(strfind(msg, testCase.Folders{2}));
            testCase.verifyEmpty(strfind(msg, testCase.Folders{3}));
        end

        function emptyEntryAmongOthersWarns(testCase)
            lastwarn('');
            PipelineManager(testCase.Folders, ...
                {testCase.RawFolder, '', 'Missing'}, testCase.ProjectRoot);
            [msg, id] = lastwarn;
            testCase.verifyEqual(id, 'Umitoolbox:PipelineManager:invalidRawFolder');
            testCase.verifySubstring(msg, '<empty>');
        end
    end
end
