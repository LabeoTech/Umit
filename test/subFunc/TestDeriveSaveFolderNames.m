classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestDeriveSaveFolderNames < matlab.unittest.TestCase
    %TESTDERIVESAVEFOLDERNAMES Naming of new SaveFolders from RawFolders.
    %
    %   Raw folders are laid out like an acquisition tree with uneven depths and
    %   repeated leaf names (several folders called "Raw"), because that is the case
    %   where plain name + suffix collides. No image data is involved.

    properties
        Root char
        Results char
    end

    methods (TestMethodSetup)
        function createRoot(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Root = fixture.Folder;
            testCase.Results = fullfile(testCase.Root, 'Results');
            mkdir(testCase.Results);
        end
    end

    methods (Test)
        function namesAreTheRawNameWithPrefixAndSuffix(testCase)
            raws = [iRaw(testCase, 'M01', 'ScanA'), iRaw(testCase, 'M02', 'ScanB')];

            r = deriveSaveFolderNames(raws, testCase.Results, Prefix="p_", Suffix="_proc");

            testCase.verifyEqual(r.Name, ["p_ScanA_proc"; "p_ScanB_proc"]);
            testCase.verifyEqual(r.SaveFolder, ...
                string(fullfile(testCase.Results, {'p_ScanA_proc'; 'p_ScanB_proc'})));
            testCase.verifyEqual(r.Status, ["Will be created"; "Will be created"]);
            testCase.verifyFalse(any(r.Blocking));
            testCase.verifyFalse(any(r.Renamed));
        end

        function noPrefixAndSuffixAddsNothing(testCase)
            raws = iRaw(testCase, 'M01', 'ScanA');
            parent = fullfile(testCase.Root, 'Other');

            r = deriveSaveFolderNames(raws, parent);

            testCase.verifyEqual(r.Name, "ScanA");
            testCase.verifyEqual(r.SaveFolder, string(fullfile(parent, 'ScanA')));
        end

        function acceptsCellstrAndCharInput(testCase)
            raw = char(iRaw(testCase, 'M01', 'ScanA'));

            fromChar = deriveSaveFolderNames(raw, testCase.Results);
            fromCell = deriveSaveFolderNames({raw}, testCase.Results);

            testCase.verifyEqual(fromChar, fromCell);
        end

        function aTrailingSeparatorOnTheRawFolderIsIgnored(testCase)
            raw = iRaw(testCase, 'M01', 'ScanA');

            r = deriveSaveFolderNames(raw + filesep, testCase.Results);

            testCase.verifyEqual(r.Name, "ScanA");
            testCase.verifyEqual(r.RawFolder, raw);
        end

        function collidingNamesGetTheParentFolderName(testCase)
            raws = [iRaw(testCase, 'M01', 'Raw'), iRaw(testCase, 'M02', 'Raw'), ...
                iRaw(testCase, 'M03', 'Unique')];

            r = deriveSaveFolderNames(raws, testCase.Results);

            % The parent of each Raw is the mouse folder (M01 etc.).
            testCase.verifyEqual(r.Name, ["M01_Raw"; "M02_Raw"; "Unique"]);
            testCase.verifyEqual(r.Renamed, [true; true; false]);
            testCase.verifyTrue(contains(r.Status(1), "Renamed (name taken)"));
            testCase.verifyFalse(contains(r.Status(3), "Renamed"));
            testCase.verifyFalse(any(r.Blocking));
        end

        function collisionGoesOneLevelUpWhenParentsAreEqualToo(testCase)
            raws = string({fullfile(testCase.Root, 'M01', '2026-12-01', 'Raw'), ...
                fullfile(testCase.Root, 'M02', '2026-12-01', 'Raw'), ...
                fullfile(testCase.Root, 'M03', '2026-12-02', 'Raw')});

            r = deriveSaveFolderNames(raws, testCase.Results, Suffix="_proc");

            testCase.verifyEqual(r.Name, ...
                ["M01_2026-12-01_Raw_proc"; "M02_2026-12-01_Raw_proc"; "M03_2026-12-02_Raw_proc"]);
            testCase.verifyTrue(all(r.Renamed));
        end

        function everyRowOfACollidingGroupIsRenamedNotJustTheLaterOnes(testCase)
            raws = [iRaw(testCase, 'M01', 'Raw'), iRaw(testCase, 'M02', 'Raw')];

            r = deriveSaveFolderNames(raws, testCase.Results);

            testCase.verifyEqual(r.Renamed, [true; true]);
            testCase.verifyNotEqual(r.Name(1), "Raw");
        end

        function collisionIsCaseInsensitive(testCase)
            raws = [iRaw(testCase, 'M01', 'RAW'), iRaw(testCase, 'M02', 'raw')];

            r = deriveSaveFolderNames(raws, testCase.Results);

            testCase.verifyEqual(r.Name, ["M01_RAW"; "M02_raw"]);
        end

        function withTheOptionOffCollisionsBlockEveryRowOfTheGroup(testCase)
            raws = [iRaw(testCase, 'M01', 'Raw'), iRaw(testCase, 'M02', 'Raw'), ...
                iRaw(testCase, 'M03', 'Unique')];

            r = deriveSaveFolderNames(raws, testCase.Results, AddParentOnCollision=false);

            testCase.verifyEqual(r.Problem, ["Duplicate name"; "Duplicate name"; ""]);
            testCase.verifyEqual(r.Blocking, [true; true; false]);
            testCase.verifyFalse(any(r.Renamed));
        end

        function theSameRawFolderTwiceStaysADuplicateWithItsPlainName(testCase)
            raw = iRaw(testCase, 'M01', 'Raw');

            r = deriveSaveFolderNames([raw, raw], testCase.Results);

            testCase.verifyEqual(r.Problem, ["Duplicate name"; "Duplicate name"]);
            testCase.verifyEqual(r.Name, ["Raw"; "Raw"]);
            testCase.verifyFalse(any(r.Renamed));
        end

        function aRenamedNameThatMeetsAnotherRowStillEndsUnique(testCase)
            % "M01_Raw" equals the plain name of the third row; joining with "_"
            % keeps them ambiguous at every level, so the pair falls back to plain
            % names. The result must still be unique and the call must terminate.
            raws = [iRaw(testCase, 'M01', 'Raw'), iRaw(testCase, 'M02', 'Raw'), ...
                iRaw(testCase, '', 'M01_Raw')];

            r = deriveSaveFolderNames(raws, testCase.Results);

            testCase.verifyEqual(numel(unique(lower(r.Name))), 3);
            testCase.verifyFalse(any(r.Blocking));
        end

        function aWholeCollisionGroupKeepsTheSameNameShape(testCase)
            raws = string({fullfile(testCase.Root, 'M01', '2026-12-01', 'Raw'), ...
                fullfile(testCase.Root, 'M02', '2026-12-01', 'Raw'), ...
                fullfile(testCase.Root, 'M03', '2026-12-02', 'Raw'), ...
                fullfile(testCase.Root, 'Other')});

            r = deriveSaveFolderNames(raws, testCase.Results);

            testCase.verifyEqual(r.Name(1:3), ["M01_2026-12-01_Raw"; "M02_2026-12-01_Raw"; ...
                "M03_2026-12-02_Raw"]);
            testCase.verifyEqual(r.Name(4), "Other");
        end

        function anExistingEmptyFolderIsReportedAndNotRenamed(testCase)
            mkdir(fullfile(testCase.Results, 'ScanA'));

            r = deriveSaveFolderNames(iRaw(testCase, 'M01', 'ScanA'), testCase.Results);

            testCase.verifyEqual(r.DiskState, "empty");
            testCase.verifyEqual(r.Status, "Exists, empty");
            testCase.verifyFalse(r.Blocking);
        end

        function anExistingFolderWithDataIsAWarningNotABlock(testCase)
            existing = fullfile(testCase.Results, 'ScanA');
            mkdir(existing);
            fid = fopen(fullfile(existing, 'green.dat'), 'w');
            fwrite(fid, 1:6, 'uint8');
            fclose(fid);

            r = deriveSaveFolderNames(iRaw(testCase, 'M01', 'ScanA'), testCase.Results);

            testCase.verifyEqual(r.DiskState, "hasData");
            testCase.verifyEqual(r.Status, "Exists, has data");
            testCase.verifyEqual(r.Problem, "");
            testCase.verifyFalse(r.Blocking);
            testCase.verifyEqual(r.Name, "ScanA");
        end

        function aFileWithTheProposedNameBlocks(testCase)
            fid = fopen(fullfile(testCase.Results, 'ScanA'), 'w');
            fclose(fid);

            r = deriveSaveFolderNames(iRaw(testCase, 'M01', 'ScanA'), testCase.Results);

            testCase.verifyEqual(r.Problem, "A file with this name exists");
            testCase.verifyTrue(r.Blocking);
        end

        function aMissingParentIsNotedButAllowed(testCase)
            parent = fullfile(testCase.Root, 'NotThereYet');

            r = deriveSaveFolderNames(iRaw(testCase, 'M01', 'ScanA'), parent);

            testCase.verifyEqual(r.Status, "Will be created (new parent folder)");
            testCase.verifyFalse(r.Blocking);
        end

        function theSameFolderAsTheRawFolderBlocks(testCase)
            raw = iRaw(testCase, 'M01', 'ScanA');
            parent = fileparts(char(raw));

            r = deriveSaveFolderNames(raw, parent);

            testCase.verifyEqual(r.Problem, "Same as RawFolder");
            testCase.verifyTrue(r.Blocking);
        end

        function aRelativeOrEmptyParentBlocksEveryRow(testCase)
            raws = [iRaw(testCase, 'M01', 'ScanA'), iRaw(testCase, 'M02', 'ScanB')];

            relative = deriveSaveFolderNames(raws, fullfile('Results', 'sub'));
            empty = deriveSaveFolderNames(raws, '');

            problem = "Create-in folder must be a full path";
            testCase.verifyEqual(relative.Problem, [problem; problem]);
            testCase.verifyEqual(empty.Problem, [problem; problem]);
            testCase.verifyEqual(relative.SaveFolder, ["", ""].');
        end

        function invalidCharactersInPrefixOrSuffixBlock(testCase)
            raws = iRaw(testCase, 'M01', 'ScanA');

            for bad = ["a/b", "a:b", "a?b", "a*b", "a|b", "a<b", "a""b"]
                r = deriveSaveFolderNames(raws, testCase.Results, Suffix=bad);
                testCase.verifyEqual(r.Problem, "Invalid prefix, suffix or name", ...
                    sprintf('Suffix "%s" should be refused.', bad));
                testCase.verifyEqual(r.SaveFolder, "");
            end
        end

        function aNameEndingInADotOrSpaceOrADeviceNameBlocks(testCase)
            raws = iRaw(testCase, 'M01', 'ScanA');

            endsWithDot = deriveSaveFolderNames(raws, testCase.Results, Suffix=".");
            endsWithSpace = deriveSaveFolderNames(raws, testCase.Results, Suffix=" ");
            device = deriveSaveFolderNames(iRaw(testCase, 'M01', 'NUL'), testCase.Results);

            testCase.verifyTrue(endsWithDot.Blocking);
            testCase.verifyTrue(endsWithSpace.Blocking);
            testCase.verifyTrue(device.Blocking);
        end

        function anEmptyRawFolderRowIsFlaggedAndTheOthersAreFine(testCase)
            raws = [iRaw(testCase, 'M01', 'ScanA'), ""];

            r = deriveSaveFolderNames(raws, testCase.Results);

            testCase.verifyEqual(r.Problem, ["", "RawFolder not set"].');
            testCase.verifyEqual(r.Blocking, [false; true]);
            testCase.verifyEqual(r.Name(2), "");
        end

        function aRawFolderWithADotInItsNameKeepsTheWholeName(testCase)
            raw = iRaw(testCase, 'M01', 'Run.1');

            r = deriveSaveFolderNames(raw, testCase.Results, Suffix="_x");

            testCase.verifyEqual(r.Name, "Run.1_x");
        end

        function noRowsGivesAnEmptyTableWithTheSameColumns(testCase)
            r = deriveSaveFolderNames(strings(0, 1), testCase.Results);
            full = deriveSaveFolderNames(iRaw(testCase, 'M01', 'ScanA'), testCase.Results);

            testCase.verifyEqual(height(r), 0);
            testCase.verifyEqual(r.Properties.VariableNames, full.Properties.VariableNames);
        end

        function neverWritesToTheDisk(testCase)
            raws = [iRaw(testCase, 'M01', 'Raw'), iRaw(testCase, 'M02', 'Raw')];
            before = dir(fullfile(testCase.Root, '**', '*'));

            deriveSaveFolderNames(raws, fullfile(testCase.Root, 'NotThereYet'), Suffix="_proc");

            after = dir(fullfile(testCase.Root, '**', '*'));
            testCase.verifyEqual(numel(after), numel(before));
            testCase.verifyFalse(isfolder(fullfile(testCase.Root, 'NotThereYet')));
        end

        function badInputTypesAreRefused(testCase)
            testCase.verifyError(@() deriveSaveFolderNames(42, testCase.Results), ...
                'Umitoolbox:DeriveSaveFolderNames:BadInput');
            testCase.verifyError(@() deriveSaveFolderNames("C:\a", ["C:\b", "C:\c"]), ...
                'Umitoolbox:DeriveSaveFolderNames:BadInput');
        end
    end
end

function raw = iRaw(testCase, mouse, leaf)
% Raw folders sit at uneven depths: one level for an empty mouse, two otherwise.
if isempty(mouse)
    raw = string(fullfile(testCase.Root, 'Mice', leaf));
else
    raw = string(fullfile(testCase.Root, 'Mice', mouse, leaf));
end
end
