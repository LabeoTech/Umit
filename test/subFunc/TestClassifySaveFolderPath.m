classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestClassifySaveFolderPath < matlab.unittest.TestCase
    %TESTCLASSIFYSAVEFOLDERPATH Status of a typed or derived SaveFolder path.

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
        function aMissingFullPathIsNew(testCase)
            info = classifySaveFolderPath(fullfile(testCase.Root, 'a', 'b'));

            testCase.verifyEqual(info.state, "new");
            testCase.verifyEqual(info.problem, "");
        end

        function anExistingEmptyFolderIsEmpty(testCase)
            folder = fullfile(testCase.Root, 'Empty');
            mkdir(folder);

            testCase.verifyEqual(classifySaveFolderPath(folder).state, "empty");
        end

        function anExistingFolderWithAFileOrASubfolderHasData(testCase)
            withFile = fullfile(testCase.Root, 'WithFile');
            mkdir(withFile);
            fclose(fopen(fullfile(withFile, 'x.txt'), 'w'));
            withFolder = fullfile(testCase.Root, 'WithFolder');
            mkdir(fullfile(withFolder, 'sub'));

            testCase.verifyEqual(classifySaveFolderPath(withFile).state, "hasData");
            testCase.verifyEqual(classifySaveFolderPath(withFolder).state, "hasData");
        end

        function aFileWithThePathIsReportedAsAFile(testCase)
            path = fullfile(testCase.Root, 'ItIsAFile');
            fclose(fopen(path, 'w'));

            testCase.verifyEqual(classifySaveFolderPath(path).state, "file");
        end

        function aTrailingSeparatorIsIgnoredButSpacesAreNot(testCase)
            folder = fullfile(testCase.Root, 'Empty');
            mkdir(folder);

            withSeparator = classifySaveFolderPath([folder filesep filesep]);
            withSpace = classifySaveFolderPath([folder ' ']);

            testCase.verifyEqual(withSeparator.state, "empty");
            testCase.verifyEqual(withSpace.state, "invalid");
        end

        function emptyAndRelativePathsAreInvalid(testCase)
            testCase.verifyEqual(classifySaveFolderPath('').problem, "SaveFolder is empty");
            testCase.verifyEqual(classifySaveFolderPath("   ").state, "invalid");
            relative = classifySaveFolderPath(fullfile('Results', 'sub'));
            testCase.verifyEqual(relative.state, "invalid");
            testCase.verifyEqual(relative.problem, "SaveFolder must be a full path");
        end

        function invalidNamesInAnyLevelAreReportedWithTheName(testCase)
            bad = {'a*b', 'a?b', 'a<b', 'a>b', 'a|b', 'a"b', 'trailingdot.', 'trailingspace ', 'NUL', 'com3.txt'};
            for iName = 1:numel(bad)
                inLeaf = classifySaveFolderPath(fullfile(testCase.Root, bad{iName}));
                inMiddle = classifySaveFolderPath(fullfile(testCase.Root, bad{iName}, 'ok'));

                testCase.verifyEqual(inLeaf.state, "invalid", bad{iName});
                testCase.verifyEqual(inMiddle.state, "invalid", bad{iName});
                testCase.verifyTrue(contains(inLeaf.problem, "Invalid folder name"), bad{iName});
            end
        end

        function theDriveColonAndAnExistingRootAreNotInvalidNames(testCase)
            [drive, ~] = strtok(testCase.Root, filesep);

            info = classifySaveFolderPath([drive filesep]);

            testCase.verifyTrue(ismember(info.state, ["empty", "hasData"]));
        end

        function agreesWithDeriveSaveFolderNamesOnWhatIsAValidName(testCase)
            raw = string(fullfile(testCase.Root, 'Mice', 'Raw'));
            suffixes = ["_ok", "a*b", "NUL", ".", " ", "a:b", "a|b", "._"];
            for suffix = suffixes
                derived = deriveSaveFolderNames(raw, testCase.Root, Suffix=suffix);
                % Concatenate: fullfile would drop a trailing space.
                classified = classifySaveFolderPath(string(testCase.Root) + filesep + "Raw" + suffix);

                testCase.verifyEqual(derived.Problem == "Invalid prefix, suffix or name", ...
                    classified.state == "invalid", sprintf('Suffix "%s".', suffix));
            end
        end

        function neverWritesToTheDisk(testCase)
            path = fullfile(testCase.Root, 'NotThereYet', 'deep');

            classifySaveFolderPath(path);

            testCase.verifyFalse(isfolder(fullfile(testCase.Root, 'NotThereYet')));
        end
    end
end
