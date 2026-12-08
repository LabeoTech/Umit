classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestImagesClassificationRepeatedTiming < matlab.unittest.TestCase
    %TESTIMAGESCLASSIFICATIONREPEATEDTIMING Warning for unevenly spaced repeats.
    %
    %   A repeated channel is saved with one uniform frame rate, but its
    %   frames sit at the positions of its slots in the cycle: when those are
    %   not evenly spaced, the true frame times deviate from the uniform grid.
    %   The importer must warn (Umitoolbox:ImagesClassification:
    %   UnevenRepeatedChannel) for such a channel, stay silent for evenly
    %   spaced repeats and for channels that are not repeated, and import the
    %   data the same way in every case.
    %
    %   Synthetic acquisitions on a non-square frame (Y ~= X).

    properties (Constant)
        Nx = 6
        Ny = 4
        FrameRateHz = 40
        Cycles = 6
        WarningId = 'Umitoolbox:ImagesClassification:UnevenRepeatedChannel'
    end

    properties (TestParameter)
        % Cycles whose repeats are NOT evenly spaced (gaps, blanks included).
        unevenCycle = struct( ...
            'adjacentPair', {{'Red', 'Green', 'Fluo #1 475 nm', 'Fluo #1 475 nm', 'Speckle'}}, ...
            'redGreenRed', {{'Red', 'Green', 'Red'}}, ...
            'adjacentTriple', {{'Red', 'Amber', 'Fluo #1 475 nm', 'Fluo #1 475 nm', 'Fluo #1 475 nm'}}, ...
            'pairAroundBlank', {{'Red', 'Red', 'Green', 'blank'}}, ...
            'blankBetweenRepeatsUnequally', {{'Red', 'blank', 'blank', 'Red', 'Green'}})
        % Cycles whose repeats ARE evenly spaced, or that repeat nothing.
        evenCycle = struct( ...
            'redGreenRedGreen', {{'Red', 'Green', 'Red', 'Green'}}, ...
            'evenWithBlanks', {{'Red', 'blank', 'Green', 'Red', 'blank', 'Green'}}, ...
            'evenTriple', {{'Fluo #1 475 nm', 'Red', 'Fluo #1 475 nm', 'Green', 'Fluo #1 475 nm', 'Speckle'}}, ...
            'blankGivesEvenSpacing', {{'Red', 'blank', 'Red', 'blank'}}, ...
            'noRepeat', {{'Red', 'Green', 'Speckle'}}, ...
            'noRepeatWithBlank', {{'Red', 'blank', 'Green'}})
    end

    methods (Test)
        function unevenRepeatsWarn(testCase, unevenCycle)
            raw = testCase.writeAcquisition(unevenCycle, {});
            testCase.verifyWarning(@() testCase.importQuietly(raw), testCase.WarningId);
        end

        function evenOrAbsentRepeatsDoNotWarn(testCase, evenCycle)
            raw = testCase.writeAcquisition(evenCycle, {});
            testCase.verifyWarningFree(@() testCase.importQuietly(raw));
        end

        function warningNamesTheChannelSlotsAndRate(testCase)
            slots = {'Red', 'Green', 'Fluo #1 475 nm', 'Fluo #1 475 nm', 'Speckle'};
            raw = testCase.writeAcquisition(slots, {});
            [~, ~] = lastwarn('');
            testCase.importQuietly(raw);
            [msg, id] = lastwarn;

            testCase.verifyEqual(id, testCase.WarningId);
            testCase.verifySubstring(msg, '"fluo_475"');
            testCase.verifySubstring(msg, 'Illumination3, Illumination4');
            testCase.verifySubstring(msg, '1/4 of 5 slots');
            testCase.verifySubstring(msg, 'fluo_475.dat');
            testCase.verifySubstring(msg, '16 Hz');     % 40 * 2 / 5
            testCase.verifySubstring(msg, 'timing may be compromised');
            testCase.verifyEmpty(strfind(msg, 'on camera'), 'No camera text for one camera.');
        end

        function eachUnevenChannelWarnsOnce(testCase)
            % Red (slots 1, 2) and Green (slots 3, 5) are both uneven.
            slots = {'Red', 'Red', 'Green', 'Speckle', 'Green'};
            raw = testCase.writeAcquisition(slots, {}); %#ok<NASGU> used in evalc
            saveFolder = testCase.newFolder(); %#ok<NASGU> used in evalc
            % evalc captures the warning text printed to the console.
            printed = evalc(['ImagesClassification(raw, saveFolder, ' ...
                '''ApplyRig'', false, ''ArchiveOldData'', false)']);
            testCase.verifyEqual(numel(strfind(printed, 'Repeated illumination channel')), 2, ...
                'One warning per uneven channel.');
            testCase.verifySubstring(printed, '"red"');
            testCase.verifySubstring(printed, '"green"');
        end

        function warningDoesNotChangeTheImport(testCase)
            % The same cycle imports to the same lengths and rates whether or
            % not it warns: Red-Green-Red (uneven) against the data checks.
            slots = {'Red', 'Green', 'Red'};
            raw = testCase.writeAcquisition(slots, {});
            saveFolder = testCase.newFolder();
            testCase.verifyWarning(@() ImagesClassification(raw, saveFolder, ...
                'ApplyRig', false, 'ArchiveOldData', false), testCase.WarningId);

            red = readDatHeader(fullfile(saveFolder, 'red.dat'));
            green = readDatHeader(fullfile(saveFolder, 'green.dat'));
            testCase.verifyEqual(datAxisSize(red, 'T'), 2 * testCase.Cycles);
            testCase.verifyEqual(datAxisSize(green, 'T'), testCase.Cycles);
            testCase.verifyEqual(double(red.frameRateHz), testCase.FrameRateHz * 2 / 3, 'RelTol', 1e-6);
            testCase.verifyEqual(double(green.frameRateHz), testCase.FrameRateHz / 3, 'RelTol', 1e-6);
        end

        function dualCameraWarnsPerCameraSequence(testCase)
            % Camera 2 repeats Fluo unevenly; camera 1 repeats Red evenly.
            cam1 = {'Red', 'Green', 'Red', 'Green'};
            cam2 = {'Fluo #1 475 nm', 'Fluo #1 475 nm', 'Speckle', 'Amber'};
            raw = testCase.writeAcquisition(cam1, cam2);
            [~, ~] = lastwarn('');
            testCase.verifyWarning(@() testCase.importQuietly(raw), testCase.WarningId);
            [msg, ~] = lastwarn;
            testCase.verifySubstring(msg, '"fluo_475" on camera 2');
            testCase.verifySubstring(msg, 'Illumination5, Illumination6', ...
                'Slots are numbered across both cameras, like info.txt.');
            testCase.verifyEmpty(strfind(msg, '"red"'), 'The even Red repeat on camera 1 does not warn.');
        end

        function dualCameraEvenRepeatsDoNotWarn(testCase)
            raw = testCase.writeAcquisition({'Red', 'Green', 'Red', 'Green'}, ...
                {'Fluo #1 475 nm', 'Speckle', 'Fluo #1 475 nm', 'Speckle'});
            testCase.verifyWarningFree(@() testCase.importQuietly(raw));
        end
    end

    methods (Access = private)
        function importQuietly(testCase, raw) %#ok<INUSD> used in evalc
            %IMPORTQUIETLY Import into a fresh folder, silencing the console.
            saveFolder = testCase.newFolder(); %#ok<NASGU> used in evalc
            evalc(['ImagesClassification(raw, saveFolder, ' ...
                '''ApplyRig'', false, ''ArchiveOldData'', false)']);
        end

        function raw = writeAcquisition(testCase, cam1, cam2)
            %WRITEACQUISITION Synthetic raw folder (info.txt + img files).
            %   cam2 empty for a single camera. Frames per camera:
            %   Cycles x non-blank slots. Every slot has exposure 3 ms.
            raw = testCase.newFolder();
            cams = {cam1, cam2};
            isDual = ~isempty(cam2);
            lines = {'Scan info', 'Camera Model: CS2100M', ...
                sprintf('FrameRateHz:%.10g', testCase.FrameRateHz), ...
                sprintf('Width: %d', testCase.Nx), sprintf('Height: %d', testCase.Ny), ...
                'Binning: 1', 'ExposureMsec: 3', 'ExposureFluoMsec: 3', 'ExposureSpeckleMsec: 3'};
            n = 0;
            for cam = 1:numel(cams)
                for s = 1:numel(cams{cam})
                    n = n + 1;
                    lines{end + 1} = sprintf('Illumination%d: %s', n, cams{cam}{s}); %#ok<AGROW>
                    lines{end + 1} = sprintf('Exposure%d: 3', n); %#ok<AGROW>
                    if isDual
                        lines{end + 1} = sprintf('Illumination%dCameraIdx: %d', n, cam); %#ok<AGROW>
                        lines{end + 1} = sprintf('Illumination%dFrameIdx: %d', n, s - 1); %#ok<AGROW>
                    end
                end
            end
            fid = fopen(fullfile(raw, 'info.txt'), 'w');
            testCase.assertNotEqual(fid, -1);
            fprintf(fid, '%s\n', lines{:});
            fclose(fid);

            fileNames = {'img_00000.bin', 'imgCam2_00000.bin'};
            [xx, yy] = meshgrid(1:testCase.Nx, 1:testCase.Ny);
            pattern = uint16((yy - 1) * testCase.Nx + xx - 1);
            for cam = 1:numel(cams)
                slots = cams{cam};
                if isempty(slots), continue, end
                nSaved = sum(~strcmpi(strtrim(slots), 'blank'));
                fid = fopen(fullfile(raw, fileNames{cam}), 'w');
                testCase.assertNotEqual(fid, -1);
                fwrite(fid, int32([0 testCase.Nx testCase.Ny 0 0]), 'int32');
                for k = 1:testCase.Cycles * nSaved
                    image = uint16(1000 * (mod(k - 1, nSaved) + 1)) + pattern;
                    fwrite(fid, uint64([k; 0; k]), 'uint64');
                    fwrite(fid, image.', 'uint16');    % x-fastest
                end
                fclose(fid);
            end
        end

        function folder = newFolder(testCase)
            folder = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
        end
    end
end
