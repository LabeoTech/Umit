classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestReadStoredRawFolder < matlab.unittest.TestCase
    %TESTREADSTOREDRAWFOLDER The RawFolder a SaveFolder remembers, read safely.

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
        function aStoredRawFolderOnDiskIsFound(testCase)
            raw = testCase.makeFolder('Raw_Mouse01');
            saveDir = testCase.makeSaveFolder('Save01', struct('folders', struct('RawFolder', raw)));

            info = readStoredRawFolder(saveDir);

            testCase.verifyEqual(info.state, "found");
            testCase.verifyEqual(info.path, string(raw));
            testCase.verifyEqual(info.stored, string(raw));
            testCase.verifyEqual(info.message, "");
        end

        function aStoredRawFolderThatIsGoneIsNotFoundAndKeepsTheStoredPath(testCase)
            gone = fullfile(testCase.Root, 'NotThere', 'Raw');
            saveDir = testCase.makeSaveFolder('Save01', struct('folders', struct('RawFolder', gone)));

            info = readStoredRawFolder(saveDir);

            testCase.verifyEqual(info.state, "notFound");
            testCase.verifyEqual(info.path, "Missing");
            testCase.verifyEqual(info.stored, string(gone));
            testCase.verifyNotEmpty(char(info.message));
        end

        function aFileWithTheStoredNameIsNotAFolder(testCase)
            file = fullfile(testCase.Root, 'ItIsAFile');
            fclose(fopen(file, 'w'));
            saveDir = testCase.makeSaveFolder('Save01', struct('folders', struct('RawFolder', file)));

            testCase.verifyEqual(readStoredRawFolder(saveDir).state, "notFound");
        end

        function aRelativeStoredPathIsNotFoundEvenWhenItResolvesHere(testCase)
            testCase.makeFolder('Raw');
            previous = cd(testCase.Root);
            restore = onCleanup(@() cd(previous));
            saveDir = testCase.makeSaveFolder('Save01', struct('folders', struct('RawFolder', 'Raw')));

            info = readStoredRawFolder(saveDir);

            testCase.verifyEqual(info.state, "notFound");
            testCase.verifyEqual(info.path, "Missing");
            clear restore
        end

        function nothingStoredIsNone(testCase)
            values = {'Missing', 'missing', '', '   ', [], 42, {'a'}};
            for iValue = 1:numel(values)
                folders = struct();
                folders.RawFolder = values{iValue};
                saveDir = testCase.makeSaveFolder(sprintf('Save%d', iValue), ...
                    struct('folders', folders));

                info = readStoredRawFolder(saveDir);

                testCase.verifyEqual(info.state, "none", sprintf('Value %d', iValue));
                testCase.verifyEqual(info.path, "Missing", sprintf('Value %d', iValue));
            end
        end

        function noDataParamsFileNoFolderAndBadInputAreNone(testCase)
            empty = testCase.makeFolder('EmptySave');

            testCase.verifyEqual(readStoredRawFolder(empty).state, "none");
            testCase.verifyEqual(readStoredRawFolder(fullfile(testCase.Root, 'NoSuchFolder')).state, "none");
            testCase.verifyEqual(readStoredRawFolder('').state, "none");
            testCase.verifyEqual(readStoredRawFolder(7).state, "none");
            testCase.verifyEqual(readStoredRawFolder(["a" "b"]).state, "none");
        end

        function theLegacyFieldsAreReadWhenTheCurrentOneIsAbsent(testCase)
            rawA = testCase.makeFolder('RawA');
            rawB = testCase.makeFolder('RawB');
            saveA = testCase.makeSaveFolder('SaveA', struct('RawFolder', rawA));
            saveB = testCase.makeSaveFolder('SaveB', struct('rawFolder', rawB));

            testCase.verifyEqual(readStoredRawFolder(saveA).path, string(rawA));
            testCase.verifyEqual(readStoredRawFolder(saveB).path, string(rawB));
        end

        function theCurrentFieldWinsOverALegacyField(testCase)
            current = testCase.makeFolder('Current');
            legacy = testCase.makeFolder('Legacy');
            saveDir = testCase.makeSaveFolder('Save01', struct( ...
                'folders', struct('RawFolder', current), 'RawFolder', legacy));

            testCase.verifyEqual(readStoredRawFolder(saveDir).path, string(current));
        end

        function surroundingSpacesAndStringInputAreAccepted(testCase)
            raw = testCase.makeFolder('Raw');
            saveDir = testCase.makeSaveFolder('Save01', struct('folders', struct('RawFolder', [' ' raw ' '])));

            info = readStoredRawFolder(string(saveDir));

            testCase.verifyEqual(info.state, "found");
            testCase.verifyEqual(info.path, string(raw));
        end

        function aCorruptFileOrOneWithoutDataParamsIsUnreadableAndDoesNotThrow(testCase)
            corrupt = testCase.makeFolder('Corrupt');
            fid = fopen(fullfile(corrupt, 'DataParams.mat'), 'w');
            fwrite(fid, 'this is not a mat file');
            fclose(fid);
            other = testCase.makeFolder('Other');
            unrelated = 1;
            save(fullfile(other, 'DataParams.mat'), 'unrelated');
            notStruct = testCase.makeFolder('NotStruct');
            DataParams = 5;
            save(fullfile(notStruct, 'DataParams.mat'), 'DataParams');

            testCase.verifyEqual(readStoredRawFolder(corrupt).state, "unreadable");
            testCase.verifyEqual(readStoredRawFolder(other).state, "unreadable");
            testCase.verifyEqual(readStoredRawFolder(notStruct).state, "unreadable");
            testCase.verifyNotEmpty(char(readStoredRawFolder(corrupt).message));
        end

        function otherInvalidFieldsInTheFileDoNotHideTheRawFolder(testCase)
            raw = testCase.makeFolder('Raw');
            saveDir = testCase.makeSaveFolder('Save01', struct( ...
                'folders', struct('RawFolder', raw), 'mask', 'not a valid mask record'));

            testCase.verifyEqual(readStoredRawFolder(saveDir).state, "found");
        end

        function readsTheFileThatTheRealDataParamsWritersProduce(testCase)
            raw = testCase.makeFolder('RawReal');
            saveDir = testCase.makeFolder('SaveReal');
            warning('off', 'all');
            restore = onCleanup(@() warning('on', 'all'));
            createDataParams(saveDir);
            updateDataParam(saveDir, 'folders.RawFolder', raw);
            clear restore

            info = readStoredRawFolder(saveDir);

            testCase.verifyEqual(info.state, "found");
            testCase.verifyEqual(info.path, string(raw));
        end

        function neverWritesToTheDisk(testCase)
            raw = testCase.makeFolder('Raw');
            saveDir = testCase.makeSaveFolder('Save01', struct('folders', struct('RawFolder', raw)));
            before = dir(saveDir);

            readStoredRawFolder(saveDir);
            after = dir(saveDir);

            testCase.verifyEqual({after.name}, {before.name});
            testCase.verifyEqual([after.datenum], [before.datenum]);
        end
    end

    methods (Access = private)
        function folder = makeFolder(testCase, name)
            folder = fullfile(testCase.Root, name);
            mkdir(folder);
        end

        function folder = makeSaveFolder(testCase, name, dataParams)
            folder = testCase.makeFolder(name);
            DataParams = dataParams;
            save(fullfile(folder, 'DataParams.mat'), 'DataParams');
        end
    end
end
