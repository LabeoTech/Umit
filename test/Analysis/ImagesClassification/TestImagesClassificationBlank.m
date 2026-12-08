classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestImagesClassificationBlank < matlab.unittest.TestCase
    %TESTIMAGESCLASSIFICATIONBLANK Blank illumination slots (bug #106).
    %
    %   A blank slot is triggered (it counts toward FrameRateHz) but its
    %   frame is never saved to img_*.bin. ImagesClassification must split
    %   each camera's frame stack by the number of NON-blank slots, divide the
    %   channel rate by ALL slots, and write no file for a blank. Blank-free
    %   acquisitions (including a repeated color) must import as before.
    %
    %   Every acquisition is synthetic: each color has its own level, each
    %   cycle adds its index, and each pixel its position, on a non-square
    %   frame (Y ~= X), so a channel swap, a shifted cycle or a transposition
    %   changes the values.

    properties (Constant)
        Nx = 6          % raw frame width (X)
        Ny = 4          % raw frame height (Y); not equal to Nx on purpose
        FrameRateHz = 40
    end

    properties (TestParameter)
        singleCase = struct( ...
            'legacyThreeColors', {{'Red', 'Green', 'Speckle'}}, ...
            'legacyRepeatedColor', {{'Red', 'Green', 'Red'}}, ...
            'blankFirst', {{'blank', 'Red', 'Green', 'Speckle'}}, ...
            'blankMiddle', {{'Red', 'blank', 'Green', 'Speckle'}}, ...
            'blankLast', {{'Red', 'Green', 'Speckle', 'blank'}}, ...
            'twoBlanksAdjacent', {{'Red', 'Green', 'blank', 'blank', 'Speckle'}}, ...
            'threeBlanksAlternating', {{'blank', 'Red', 'blank', 'Green', 'blank', 'Speckle'}}, ...
            'threeBlanksAdjacent', {{'Red', 'blank', 'blank', 'blank', 'Green', 'Speckle'}}, ...
            'oneColorThenBlank', {{'Red', 'blank'}}, ...
            'blankThenOneColor', {{'blank', 'Speckle'}}, ...
            'fourColorsOneBlank', {{'Red', 'Green', 'blank', 'Fluo #1 475 nm', 'Speckle'}}, ...
            'repeatedColorWithBlank', {{'Red', 'Green', 'Red', 'blank'}}, ...
            'caseAndSpacesOfBlank', {{'Red', ' BLANK ', 'Green'}})
        extraFrames = {0, 1}
        dualCase = struct( ...
            'noBlankControl', struct( ...
                'cam1', {{'Red', 'Green'}}, 'cam2', {{'Fluo #1 475 nm', 'Speckle'}}), ...
            'blankLastOnBothCameras', struct( ...
                'cam1', {{'Red', 'Green', 'blank'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'Speckle', 'blank'}}), ...
            'blankOnCamera1Only', struct( ...
                'cam1', {{'Red', 'Green', 'blank'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'Speckle', 'Amber'}}), ...
            'blankOnCamera2Only', struct( ...
                'cam1', {{'Red', 'Green', 'Amber'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'Speckle', 'blank'}}), ...
            'blankInDifferentSlots', struct( ...
                'cam1', {{'blank', 'Red', 'Green'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'blank', 'Speckle'}}), ...
            'oneColorPerCamera', struct( ...
                'cam1', {{'Red', 'blank'}}, 'cam2', {{'Green', 'blank'}}), ...
            'tenOrMoreEntries', struct( ...
                'cam1', {{'Red', 'blank', 'Green', 'blank', 'Speckle', 'blank'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'blank', 'Amber', 'blank', 'blank', 'blank'}}))
    end

    methods (Test)
        function singleCameraImport(testCase, singleCase, extraFrames)
            % Channels, lengths, rates and values for one camera; a partial
            % last cycle (extraFrames) is discarded.
            spec = struct('cam1', {singleCase}, 'cam2', {{}}, ...
                'cycles', 12, 'extra', [extraFrames 0]);
            testCase.verifyImport(spec);
        end

        function dualCameraImport(testCase, dualCase)
            spec = struct('cam1', {dualCase.cam1}, 'cam2', {dualCase.cam2}, ...
                'cycles', 10, 'extra', [0 0]);
            testCase.verifyImport(spec);
        end

        function dualCameraPartialCyclesDifferPerCamera(testCase)
            % A blank on one camera only gives the cameras different frame
            % counts; each stops at its own point of the cycle.
            spec = struct('cam1', {{'Red', 'Green', 'blank'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'Speckle', 'Amber'}}, ...
                'cycles', 10, 'extra', [1 2]);
            testCase.verifyImport(spec);
        end

        function everySlotBlankIsAnError(testCase)
            spec = struct('cam1', {{'blank', 'blank'}}, 'cam2', {{}}, ...
                'cycles', 3, 'extra', [0 0]);
            raw = testCase.writeAcquisition(spec);
            testCase.verifyError(@() ImagesClassification(raw, testCase.newFolder(), ...
                'ApplyRig', false, 'ArchiveOldData', false), ...
                'Umitoolbox:ImagesClassification:NoImagedIllumination');
        end

        function readInfoFileKeepsTenOrMoreIlluminations(testCase)
            % Blank slots add entries: Illumination10 must not overwrite
            % Illumination1.
            slots = {'Red', 'Green', 'Speckle', 'Amber', 'Fluo #1 475 nm', ...
                'blank', 'blank', 'blank', 'blank', 'blank', 'Red', 'blank'};
            raw = testCase.writeAcquisition(struct('cam1', {slots}, 'cam2', {{}}, ...
                'cycles', 2, 'extra', [0 0]));
            info = ReadInfoFile(raw);

            names = fieldnames(info);
            illum = names(startsWith(names, 'Illumination'));
            testCase.verifyEqual(numel(illum), numel(slots));
            for k = 1:numel(slots)
                entry = info.(sprintf('Illumination%d', k));
                testCase.verifyEqual(entry.Color, slots{k}, sprintf('entry %d', k));
                testCase.verifyEqual(entry.ID, k);
            end
            testCase.verifyEqual(info.MultiCam, 0);
        end

        function readInfoFileKeepsCameraAndSlotIndexBeyondNine(testCase)
            cam1 = {'Red', 'blank', 'Green', 'blank', 'Speckle', 'blank'};
            cam2 = {'Fluo #1 475 nm', 'blank', 'Amber', 'blank', 'blank', 'blank'};
            raw = testCase.writeAcquisition(struct('cam1', {cam1}, 'cam2', {cam2}, ...
                'cycles', 2, 'extra', [0 0]));
            info = ReadInfoFile(raw);

            testCase.verifyEqual(info.MultiCam, 1);
            testCase.verifyEqual(info.Illumination1.CamIdx, 1);
            testCase.verifyEqual(info.Illumination1.FrameIdx, 0);
            testCase.verifyEqual(info.Illumination10.Color, 'blank');
            testCase.verifyEqual(info.Illumination10.CamIdx, 2);
            testCase.verifyEqual(info.Illumination10.FrameIdx, 3);
            testCase.verifyEqual(info.Illumination12.CamIdx, 2);
            testCase.verifyEqual(info.Illumination12.FrameIdx, 5);
        end

        function isBlankIlluminationMatchesOnlyTheBlankSlot(testCase)
            testCase.verifyTrue(isBlankIllumination('blank'));
            testCase.verifyTrue(isBlankIllumination('Blank'));
            testCase.verifyTrue(isBlankIllumination("  BLANK "));
            testCase.verifyFalse(isBlankIllumination('Red'));
            testCase.verifyFalse(isBlankIllumination('blanket'));
            testCase.verifyFalse(isBlankIllumination('no blank'));
            testCase.verifyFalse(isBlankIllumination('Fluo #1 475 nm'));
            testCase.verifyFalse(isBlankIllumination(''));
            testCase.verifyFalse(isBlankIllumination(5));
            testCase.verifyEqual(isBlankIllumination({'Red', 'blank', 'Green'}), ...
                [false true false]);
            testCase.verifyEqual(isBlankIllumination(["blank" "Red"]), [true false]);
            testCase.verifyEmpty(isBlankIllumination({}));
        end

        function applyTform2CamsSkipsBlankSlots(testCase)
            % A blank has no channel file: the camera-2 list must not ask
            % for blank.dat.
            folder = testCase.newFolder();
            frameSize = [8, 12];
            AcqInfoStream = struct('Width', frameSize(2), 'Height', frameSize(1), ...
                'FrameRateHz', 1, 'MultiCam', 1, 'Binning', 2, 'BinningSpatial', 1);
            AcqInfoStream.Illumination1 = struct('Color', 'Red', 'CamIdx', 1, 'FrameIdx', 0);
            AcqInfoStream.Illumination2 = struct('Color', 'blank', 'CamIdx', 1, 'FrameIdx', 1);
            AcqInfoStream.Illumination3 = struct('Color', 'Green', 'CamIdx', 2, 'FrameIdx', 0);
            AcqInfoStream.Illumination4 = struct('Color', 'blank', 'CamIdx', 2, 'FrameIdx', 1);
            save(fullfile(folder, 'AcqInfos.mat'), 'AcqInfoStream');
            writeTestDat(fullfile(folder, 'red.dat'), zeros(frameSize, 'single'), 1);
            writeTestDat(fullfile(folder, 'green.dat'), zeros(frameSize, 'single'), 1);
            tform = affine2d([1 0 0; 0 1 0; 4 -2 1]);
            tformInfo = struct('Binning', 2, 'BinningSpatial', 1, 'Rotation', 0, ...
                'X_Offset', 0, 'Y_Offset', 0);

            [status, warnmsg] = applyTform2Cams(folder, tform, tformInfo);

            testCase.verifyTrue(status, warnmsg);
            testCase.verifyFalse(isfile(fullfile(folder, 'blank.dat')));
        end
    end

    methods (Access = private)
        function verifyImport(testCase, spec)
            %VERIFYIMPORT Import a synthetic acquisition and check every channel.
            raw = testCase.writeAcquisition(spec);
            saveFolder = testCase.newFolder();
            ImagesClassification(raw, saveFolder, 'ApplyRig', false, 'ArchiveOldData', false);

            cams = {spec.cam1, spec.cam2};
            expectedNames = {};
            expectedCams = [];
            for cam = 1:2
                if isempty(cams{cam}), continue, end
                channels = testCase.expectedChannels(cams{cam}, spec.cycles, spec.extra(cam));
                expectedNames = [expectedNames, {channels.file}]; %#ok<AGROW>
                expectedCams = [expectedCams, repmat(cam, 1, numel(channels))]; %#ok<AGROW>
                for k = 1:numel(channels)
                    testCase.verifyChannel(saveFolder, channels(k));
                end
            end

            written = dir(fullfile(saveFolder, '*.dat'));
            testCase.verifyEqual(sort({written.name}), sort(expectedNames), ...
                'Only the non-blank channels are written (no blank.dat or fluo.dat).');

            S = load(fullfile(saveFolder, 'AcqInfos.mat'), 'AcqInfoStream');
            imported = S.AcqInfoStream.ImportedChannels;
            [~, order] = sort({imported.DatFile});
            [~, expectedOrder] = sort(expectedNames);
            testCase.verifyEqual({imported(order).DatFile}, expectedNames(expectedOrder));
            testCase.verifyEqual([imported(order).CamIdx], expectedCams(expectedOrder));
        end

        function verifyChannel(testCase, saveFolder, channel)
            path = fullfile(saveFolder, channel.file);
            testCase.assertTrue(isfile(path), channel.file);
            [data, info] = loadData(path);
            testCase.verifySize(data, [testCase.Ny testCase.Nx channel.T], channel.file);
            % The .dat header stores the rate in single precision.
            testCase.verifyEqual(double(info.frameRateHz), channel.rate, 'RelTol', 1e-6, ...
                [channel.file ' frame rate']);
            [xx, yy] = meshgrid(1:testCase.Nx, 1:testCase.Ny);
            pattern = (yy - 1) * testCase.Nx + xx - 1;
            cycleOfFrame = reshape(ceil((1:channel.T) / channel.repeat), 1, 1, []);
            expected = single(channel.level + pattern + cycleOfFrame);
            testCase.verifyEqual(data, expected, [channel.file ' pixel values']);
        end

        function channels = expectedChannels(testCase, slots, cycles, extra)
            %EXPECTEDCHANNELS Channels one camera must produce.
            %   The rate divides by every slot, the frame stack by the saved
            %   slots; a partial last cycle is dropped.
            saved = find(~strcmpi(strtrim(slots), 'blank'));
            nSaved = numel(saved);
            nSlots = numel(slots);
            fullCycles = floor((cycles * nSaved + extra) / nSaved);
            channels = struct('file', {}, 'level', {}, 'repeat', {}, 'T', {}, 'rate', {});
            for s = saved
                file = testCase.datName(slots{s});
                idx = find(strcmp({channels.file}, file));
                if isempty(idx)
                    channels(end + 1) = struct('file', file, ...
                        'level', testCase.levelOf(slots{s}), 'repeat', 1, ...
                        'T', 0, 'rate', 0); %#ok<AGROW>
                else
                    channels(idx).repeat = channels(idx).repeat + 1;
                end
            end
            for k = 1:numel(channels)
                channels(k).T = fullCycles * channels(k).repeat;
                channels(k).rate = testCase.FrameRateHz * channels(k).repeat / nSlots;
            end
        end

        function raw = writeAcquisition(testCase, spec)
            %WRITEACQUISITION Write a synthetic raw folder (info.txt, img files).
            %   spec.cam1 / spec.cam2: slot colors of each camera (cam2 empty
            %   for a single camera). Frames per camera: cycles x non-blank
            %   slots + extra. A single-camera info.txt has no CameraIdx or
            %   FrameIdx lines, like a legacy one.
            raw = testCase.newFolder();
            cams = {spec.cam1, spec.cam2};
            isDual = ~isempty(spec.cam2);

            lines = {'Scan info', 'Camera Model: CS2100M', ...
                sprintf('FrameRateHz:%.10g', testCase.FrameRateHz), ...
                sprintf('Width: %d', testCase.Nx), sprintf('Height: %d', testCase.Ny), ...
                'Binning: 1', 'ExposureMsec: 3', 'ExposureFluoMsec: 3', ...
                'ExposureSpeckleMsec: 3'};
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
                saved = find(~strcmpi(strtrim(slots), 'blank'));
                nSaved = numel(saved);
                if nSaved == 0
                    nFrames = 2;    % a stack the importer must refuse
                else
                    nFrames = spec.cycles * nSaved + spec.extra(cam);
                end
                fid = fopen(fullfile(raw, fileNames{cam}), 'w');
                testCase.assertNotEqual(fid, -1);
                fwrite(fid, int32([0 testCase.Nx testCase.Ny 0 0]), 'int32');
                for k = 1:nFrames
                    if nSaved == 0
                        image = zeros(testCase.Ny, testCase.Nx, 'uint16');
                    else
                        slot = saved(mod(k - 1, nSaved) + 1);
                        cycle = floor((k - 1) / nSaved) + 1;
                        image = uint16(testCase.levelOf(slots{slot}) + cycle) + pattern;
                    end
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

    methods (Static, Access = private)
        function level = levelOf(color)
            %LEVELOF Base pixel value of a color (distinct per output channel).
            if contains(color, 'red', 'IgnoreCase', true)
                level = 1000;
            elseif contains(color, 'green', 'IgnoreCase', true)
                level = 2000;
            elseif contains(color, 'amber', 'IgnoreCase', true)
                level = 2500;
            elseif contains(color, 'speckle', 'IgnoreCase', true)
                level = 3000;
            else
                level = 4000;
            end
        end

        function file = datName(color)
            %DATNAME Output file ImagesClassification names for a color.
            if contains(color, 'red', 'IgnoreCase', true)
                file = 'red.dat';
            elseif contains(color, 'green', 'IgnoreCase', true)
                file = 'green.dat';
            elseif contains(color, 'amber', 'IgnoreCase', true)
                file = 'yellow.dat';
            elseif contains(color, 'speckle', 'IgnoreCase', true)
                file = 'speckle.dat';
            else
                wave = regexp(color, '[0-9]{3}', 'match');
                file = ['fluo_' wave{1} '.dat'];
            end
        end
    end
end
