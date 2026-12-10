classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestCreateSaveFolders < matlab.unittest.TestCase
    %TESTCREATESAVEFOLDERS Creating missing SaveFolders and undoing exactly that.
    %
    %   The rollback must remove only what the call created, only when still
    %   empty, and never a folder that existed before.

    properties
        Root char
    end

    methods (TestMethodSetup)
        function createRoot(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Root = fixture.Folder;
        end
    end

    methods (Test)
        function createsMissingFoldersAndReportsThem(testCase)
            a = fullfile(testCase.Root, 'Results', 'A');
            b = fullfile(testCase.Root, 'Results', 'B');

            report = createSaveFolders({a, b});

            testCase.verifyTrue(report.success);
            testCase.verifyTrue(isfolder(a));
            testCase.verifyTrue(isfolder(b));
            % The shared parent is created once, first.
            testCase.verifyEqual(report.created, ...
                {fullfile(testCase.Root, 'Results'); a; b});
            testCase.verifyEmpty(report.existing);
            testCase.verifyEqual(report.failed, '');
        end

        function leavesExistingFoldersAloneAndListsThem(testCase)
            existing = fullfile(testCase.Root, 'Old');
            mkdir(existing);
            marker = fullfile(existing, 'keep.txt');
            fclose(fopen(marker, 'w'));
            fresh = fullfile(testCase.Root, 'New');

            report = createSaveFolders({existing, fresh});

            testCase.verifyEqual(report.existing, {existing});
            testCase.verifyEqual(report.created, {fresh});
            testCase.verifyTrue(isfile(marker));
        end

        function acceptsStringsAndCharAndIgnoresTrailingSeparatorsAndRepeats(testCase)
            folder = fullfile(testCase.Root, 'Once');

            report = createSaveFolders([string(folder) + filesep, string(folder)]);

            testCase.verifyEqual(report.created, {folder});
            testCase.verifyTrue(report.success);

            report = createSaveFolders(char(folder));
            testCase.verifyEqual(report.existing, {folder});
        end

        function aRelativePathIsRefusedBeforeAnythingIsCreated(testCase)
            good = fullfile(testCase.Root, 'Good');

            testCase.verifyError(@() createSaveFolders({good, fullfile('rel', 'sub')}), ...
                'Umitoolbox:CreateSaveFolders:NotAbsolute');
            testCase.verifyFalse(isfolder(good));
        end

        function emptyOrWrongTypedInputIsRefused(testCase)
            testCase.verifyError(@() createSaveFolders({''}), ...
                'Umitoolbox:CreateSaveFolders:BadInput');
            testCase.verifyError(@() createSaveFolders(42), ...
                'Umitoolbox:CreateSaveFolders:BadInput');
        end

        function stopsAtTheFirstFolderThatCannotBeCreated(testCase)
            first = fullfile(testCase.Root, 'First');
            blocker = fullfile(testCase.Root, 'ItIsAFile');
            fclose(fopen(blocker, 'w'));
            bad = fullfile(blocker, 'Sub');
            last = fullfile(testCase.Root, 'Last');

            report = createSaveFolders({first, bad, last});

            testCase.verifyFalse(report.success);
            testCase.verifyEqual(report.created, {first});
            testCase.verifyNotEmpty(report.failed);
            testCase.verifyFalse(isfolder(last), 'Nothing after the failure is attempted.');
        end

        function rollbackRemovesWhatWasCreatedDeepestFirst(testCase)
            a = fullfile(testCase.Root, 'Results', 'A');

            [report, rollback] = createSaveFolders({a});
            [removed, kept] = rollback();

            testCase.verifyEqual(removed, {a; fullfile(testCase.Root, 'Results')});
            testCase.verifyEmpty(kept);
            testCase.verifyFalse(isfolder(fullfile(testCase.Root, 'Results')));
            testCase.verifyEqual(numel(report.created), 2);
        end

        function rollbackNeverRemovesAFolderThatExistedBefore(testCase)
            old = fullfile(testCase.Root, 'Old');
            mkdir(old);
            fresh = fullfile(testCase.Root, 'New');

            [~, rollback] = createSaveFolders({old, fresh});
            removed = rollback();

            testCase.verifyEqual(removed, {fresh});
            testCase.verifyTrue(isfolder(old));
        end

        function rollbackKeepsAFolderThatNowHoldsSomething(testCase)
            a = fullfile(testCase.Root, 'A');
            b = fullfile(testCase.Root, 'B');
            [~, rollback] = createSaveFolders({a, b});
            marker = fullfile(a, 'result.txt');
            fclose(fopen(marker, 'w'));

            [removed, kept] = rollback();

            testCase.verifyEqual(removed, {b});
            testCase.verifyEqual(kept, {a});
            testCase.verifyTrue(isfile(marker));
        end

        function rollbackAfterAFailureUndoesTheEarlierCreations(testCase)
            first = fullfile(testCase.Root, 'First');
            blocker = fullfile(testCase.Root, 'ItIsAFile');
            fclose(fopen(blocker, 'w'));

            [report, rollback] = createSaveFolders({first, fullfile(blocker, 'Sub')});
            rollback();

            testCase.verifyFalse(report.success);
            testCase.verifyFalse(isfolder(first));
            testCase.verifyTrue(isfile(blocker));
        end

        function rollbackIsSafeToCallTwice(testCase)
            a = fullfile(testCase.Root, 'A');
            [~, rollback] = createSaveFolders({a});

            first = rollback();
            second = rollback();

            testCase.verifyEqual(first, {a});
            testCase.verifyEmpty(second);
        end
    end
end
