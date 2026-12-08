classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestImagesClassificationExposure < matlab.unittest.TestCase
    %TESTIMAGESCLASSIFICATIONEXPOSURE Per-slot exposure of imported channels.
    %
    %   OiS200 acquisitions from V5.4.3 on write one "ExposureN" line per
    %   "IlluminationN". In advanced illumination the general fields
    %   (ExposureMsec, ExposureFluoMsec, ExposureSpeckleMsec) do not describe
    %   the slots, so the importer must take the exposure of every channel
    %   from its own slot. Legacy info.txt files have no ExposureN; they keep
    %   the exposure taken from the general fields by color.
    %
    %   Every acquisition is synthetic, on a non-square frame (Y ~= X). The
    %   general fields hold values different from every slot exposure so a
    %   channel that read the wrong source is visible.

    properties (Constant)
        Nx = 6
        Ny = 4
        FrameRateHz = 40
        Cycles = 5
    end

    methods (Test)
        %% ReadInfoFile

        function readInfoFileStoresExposureInsideEachIllumination(testCase)
            raw = testCase.writeAcquisition(struct( ...
                'cam1', {{'Red', 'Green', 'blank', 'Speckle'}}, 'cam2', {{}}, ...
                'exposure', [2 4 2.5 1.5], 'general', [9 8 7]));
            info = ReadInfoFile(raw);

            testCase.verifyEqual(info.Illumination1.Exposure, 2);
            testCase.verifyEqual(info.Illumination2.Exposure, 4);
            testCase.verifyEqual(info.Illumination3.Exposure, 2.5);
            testCase.verifyEqual(info.Illumination4.Exposure, 1.5);
            testCase.verifyEqual(info.Illumination1.Color, 'Red');
            testCase.verifyEqual(info.Illumination4.ID, 4);
            names = fieldnames(info);
            testCase.verifyEmpty(names(~cellfun(@isempty, regexp(names, '^Exposure\d+$', 'once'))), ...
                'ExposureN is stored inside IlluminationN, not as a loose field.');
            testCase.verifyEqual([info.ExposureMsec info.ExposureFluoMsec info.ExposureSpeckleMsec], ...
                [9 8 7], 'The general fields are still read.');
        end

        function readInfoFileKeepsExposureBeyondNineSlots(testCase)
            slots = {'Red', 'Green', 'Speckle', 'Amber', 'blank', 'blank', 'blank', ...
                'blank', 'blank', 'blank', 'Red', 'blank'};
            expo = 1:numel(slots);
            raw = testCase.writeAcquisition(struct('cam1', {slots}, 'cam2', {{}}, ...
                'exposure', expo + 0.5, 'general', [9 9 9]));
            info = ReadInfoFile(raw);
            for k = 1:numel(slots)
                testCase.verifyEqual(info.(sprintf('Illumination%d', k)).Exposure, expo(k) + 0.5, ...
                    sprintf('slot %d', k));
            end
        end

        function readInfoFileLegacyHasNoSlotExposure(testCase)
            raw = testCase.writeAcquisition(struct( ...
                'cam1', {{'Red', 'Green', 'Speckle'}}, 'cam2', {{}}, ...
                'exposure', [], 'general', [3 6 5]));
            info = ReadInfoFile(raw);
            for k = 1:3
                testCase.verifyFalse(isfield(info.(sprintf('Illumination%d', k)), 'Exposure'));
            end
            names = fieldnames(info);
            testCase.verifyEmpty(names(~cellfun(@isempty, regexp(names, '^Exposure\d+$', 'once'))));
        end

        function readInfoFileKeepsAnOrphanExposureOutOfIllumination(testCase)
            % An ExposureN with no IlluminationN must not create a half-built
            % Illumination entry (it would break the importer's slot count).
            raw = testCase.writeAcquisition(struct( ...
                'cam1', {{'Red', 'Green'}}, 'cam2', {{}}, ...
                'exposure', [2 4], 'general', [3 3 3]));
            fid = fopen(fullfile(raw, 'info.txt'), 'a');
            fprintf(fid, 'Exposure7: 5\n');
            fclose(fid);
            info = ReadInfoFile(raw);
            testCase.verifyFalse(isfield(info, 'Illumination7'));
            testCase.verifyEqual(info.Exposure7, 5);
        end

        %% ImagesClassification: per-slot exposure

        function advancedIlluminationUsesSlotExposures(testCase)
            % Slots with distinct exposures; the general fields (9/8/7) are
            % ignored.
            spec = struct('cam1', {{'Red', 'Green', 'Speckle'}}, 'cam2', {{}}, ...
                'exposure', [2 4 1.5], 'general', [9 8 7]);
            testCase.verifyImport(spec, struct( ...
                'red', 2, 'green', 4, 'speckle', 1.5));
        end

        function everyColorFamilyUsesItsOwnSlot(testCase)
            spec = struct( ...
                'cam1', {{'Red', 'Amber', 'Green', 'Fluo #1 475 nm', 'Fluo #2 567 nm', 'Speckle'}}, ...
                'cam2', {{}}, 'exposure', [2 3 4 7 6 1.5], 'general', [9 8 7]);
            testCase.verifyImport(spec, struct('red', 2, 'yellow', 3, 'green', 4, ...
                'fluo_475', 7, 'fluo_567', 6, 'speckle', 1.5));
        end

        function blankSlotExposureIsNotUsed(testCase)
            % The blank's exposure (2.5 / 3.5) belongs to no channel, and
            % the blank sits anywhere in the cycle.
            for slots = {{'Red', 'Green', 'blank', 'Speckle'}, ...
                         {'blank', 'Red', 'Green', 'Speckle'}, ...
                         {'Red', 'Green', 'Speckle', 'blank'}}
                cycle = slots{1};
                spec = struct('cam1', {cycle}, 'cam2', {{}}, ...
                    'exposure', testCase.exposuresFor(cycle, [2 4 1.5], 3.5), ...
                    'general', [9 8 7]);
                testCase.verifyImport(spec, struct('red', 2, 'green', 4, 'speckle', 1.5));
            end
        end

        function repeatedColorWithTheSameExposureIsImported(testCase)
            spec = struct('cam1', {{'Red', 'Fluo #1 475 nm', 'Fluo #1 475 nm', 'blank', 'Speckle'}}, ...
                'cam2', {{}}, 'exposure', [2 5 5 2.5 1.5], 'general', [9 8 7]);
            testCase.verifyImport(spec, struct('red', 2, 'fluo_475', 5, 'speckle', 1.5));
        end

        function repeatedColorWithDifferentExposuresIsRefused(testCase)
            spec = struct('cam1', {{'Red', 'Fluo #1 475 nm', 'Fluo #1 475 nm'}}, ...
                'cam2', {{}}, 'exposure', [2 5 8], 'general', [9 8 7]);
            raw = testCase.writeAcquisition(spec);
            testCase.verifyError(@() ImagesClassification(raw, testCase.newFolder(), ...
                'ApplyRig', false, 'ArchiveOldData', false), ...
                'Umitoolbox:ImagesClassification:InconsistentRepeatedExposure');
        end

        function repeatedColorErrorNamesTheSlotsAndExposures(testCase)
            % Slots 3 and 4 (not 1 and 2) are the conflicting ones, so the
            % message must carry the info.txt numbering and both values.
            spec = struct('cam1', {{'Red', 'Green', 'Fluo #1 475 nm', 'Fluo #1 475 nm'}}, ...
                'cam2', {{}}, 'exposure', [2 4 14.2 4.3], 'general', [9 8 7]);
            raw = testCase.writeAcquisition(spec);
            try
                ImagesClassification(raw, testCase.newFolder(), ...
                    'ApplyRig', false, 'ArchiveOldData', false);
                testCase.verifyFail('The import must be refused.');
            catch ME
                testCase.verifyEqual(ME.identifier, ...
                    'Umitoolbox:ImagesClassification:InconsistentRepeatedExposure');
                testCase.verifySubstring(ME.message, 'fluo_475');
                testCase.verifySubstring(ME.message, 'Illumination3 = 14.2 ms');
                testCase.verifySubstring(ME.message, 'Illumination4 = 4.3 ms');
                testCase.verifySubstring(ME.message, 'fluo_475.dat');
            end
        end

        function dualCameraUsesSlotExposures(testCase)
            spec = struct('cam1', {{'Red', 'Green', 'blank'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'Speckle', 'blank'}}, ...
                'exposure', [2 4 2.5 7 1.5 3.5], 'general', [9 8 7]);
            testCase.verifyImport(spec, struct('red', 2, 'green', 4, ...
                'fluo_475', 7, 'speckle', 1.5));
        end

        function slotExposureFromTheNewFormatIsKeptInAcqInfos(testCase)
            % ImportedChannels carries the same exposure as the .dat header.
            spec = struct('cam1', {{'Red', 'Speckle'}}, 'cam2', {{}}, ...
                'exposure', [2 1.5], 'general', [9 8 7]);
            saveFolder = testCase.importSpec(spec);
            S = load(fullfile(saveFolder, 'AcqInfos.mat'), 'AcqInfoStream');
            testCase.verifyEqual(S.AcqInfoStream.Illumination2.Exposure, 1.5);
            testCase.verifyEqual(S.AcqInfoStream.ExposureMsec, 9, ...
                'AcqInfos.mat keeps the raw general fields untouched.');
        end

        %% ImagesClassification: legacy (no ExposureN)

        function legacyUsesGeneralExposureByColor(testCase)
            % Red/amber/green: ExposureMsec; speckle: ExposureSpeckleMsec;
            % other colors: ExposureFluoMsec.
            spec = struct( ...
                'cam1', {{'Red', 'Amber', 'Green', 'Fluo #1 475 nm', 'Speckle'}}, ...
                'cam2', {{}}, 'exposure', [], 'general', [3 6 5]);
            testCase.verifyImport(spec, struct('red', 3, 'yellow', 3, 'green', 3, ...
                'fluo_475', 6, 'speckle', 5));
        end

        function legacyWithoutFluoAndSpeckleFieldsUsesExposureMsec(testCase)
            % The oldest versions write only ExposureMsec.
            spec = struct('cam1', {{'Red', 'Green', 'Speckle'}}, 'cam2', {{}}, ...
                'exposure', [], 'general', [3 NaN NaN]);
            testCase.verifyImport(spec, struct('red', 3, 'green', 3, 'speckle', 3));
        end

        function legacyDualCameraUsesGeneralExposure(testCase)
            spec = struct('cam1', {{'Red', 'Green'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'Speckle'}}, ...
                'exposure', [], 'general', [3 6 5]);
            testCase.verifyImport(spec, struct('red', 3, 'green', 3, ...
                'fluo_475', 6, 'speckle', 5));
        end

        %% ImagesClassification: corrupt per-slot exposure

        function exposureGivenForOnlySomeSlotsIsRefused(testCase)
            spec = struct('cam1', {{'Red', 'Green', 'Speckle'}}, 'cam2', {{}}, ...
                'exposure', [2 NaN 1.5], 'general', [9 8 7]);
            raw = testCase.writeAcquisition(spec);
            testCase.verifyError(@() ImagesClassification(raw, testCase.newFolder(), ...
                'ApplyRig', false, 'ArchiveOldData', false), ...
                'Umitoolbox:ImagesClassification:IncompleteSlotExposure');
        end

        function nonPositiveOrNonNumericSlotExposureIsRefused(testCase)
            for bad = {'0', '-1', 'abc'}
                spec = struct('cam1', {{'Red', 'Green'}}, 'cam2', {{}}, ...
                    'exposure', [2 4], 'general', [9 8 7], 'rawExposure', {{'', bad{1}}});
                raw = testCase.writeAcquisition(spec);
                testCase.verifyError(@() ImagesClassification(raw, testCase.newFolder(), ...
                    'ApplyRig', false, 'ArchiveOldData', false), ...
                    'Umitoolbox:ImagesClassification:InvalidSlotExposure', bad{1});
            end
        end
    end

    methods (Access = private)
        function exposure = exposuresFor(~, slots, colorExposure, blankExposure)
            %EXPOSURESFOR Exposure vector for a cycle: colors in order, blanks fixed.
            exposure = zeros(1, numel(slots));
            nextColor = 1;
            for k = 1:numel(slots)
                if strcmpi(strtrim(slots{k}), 'blank')
                    exposure(k) = blankExposure;
                else
                    exposure(k) = colorExposure(nextColor);
                    nextColor = nextColor + 1;
                end
            end
        end

        function saveFolder = importSpec(testCase, spec)
            raw = testCase.writeAcquisition(spec);
            saveFolder = testCase.newFolder();
            ImagesClassification(raw, saveFolder, 'ApplyRig', false, 'ArchiveOldData', false);
        end

        function verifyImport(testCase, spec, expected)
            %VERIFYIMPORT Import and check each channel's exposure everywhere.
            %   expected: struct of channel tag -> exposure (ms). The .dat
            %   header and AcqInfos.ImportedChannels must both carry it, and
            %   no other channel may be written.
            saveFolder = testCase.importSpec(spec);
            tags = fieldnames(expected);

            written = dir(fullfile(saveFolder, '*.dat'));
            testCase.verifyEqual(sort({written.name}), sort(strcat(tags', '.dat')));

            S = load(fullfile(saveFolder, 'AcqInfos.mat'), 'AcqInfoStream');
            imported = S.AcqInfoStream.ImportedChannels;
            for k = 1:numel(tags)
                tag = tags{k};
                hdr = readDatHeader(fullfile(saveFolder, [tag '.dat']));
                testCase.verifyEqual(hdr.exposureMsec, expected.(tag), 'AbsTol', 1e-12, ...
                    [tag ' .dat header exposure']);
                entry = imported(strcmp({imported.Tag}, tag));
                testCase.assertNumElements(entry, 1, tag);
                testCase.verifyEqual(entry.ExposureMsec, expected.(tag), 'AbsTol', 1e-12, ...
                    [tag ' ImportedChannels exposure']);
            end
        end

        function raw = writeAcquisition(testCase, spec)
            %WRITEACQUISITION Write a synthetic raw folder (info.txt, img files).
            %   spec.cam1 / spec.cam2: slot colors (cam2 empty for one camera).
            %   spec.exposure: per-slot ExposureN values in slot order over
            %   both cameras; [] writes no ExposureN line (legacy); NaN skips
            %   that slot's line. spec.general: [ExposureMsec, Fluo, Speckle];
            %   NaN omits the line. spec.rawExposure (optional, cell): text to
            %   write instead of the number for a slot ('' keeps the number).
            raw = testCase.newFolder();
            cams = {spec.cam1, spec.cam2};
            isDual = ~isempty(spec.cam2);

            lines = {'Scan info', 'Camera Model: CS2100M', ...
                sprintf('FrameRateHz:%.10g', testCase.FrameRateHz), ...
                sprintf('Width: %d', testCase.Nx), sprintf('Height: %d', testCase.Ny), ...
                'Binning: 1'};
            general = {'ExposureMsec', 'ExposureFluoMsec', 'ExposureSpeckleMsec'};
            for g = 1:3
                if ~isnan(spec.general(g))
                    lines{end + 1} = sprintf('%s: %.10g', general{g}, spec.general(g)); %#ok<AGROW>
                end
            end
            n = 0;
            for cam = 1:numel(cams)
                for s = 1:numel(cams{cam})
                    n = n + 1;
                    lines{end + 1} = sprintf('Illumination%d: %s', n, cams{cam}{s}); %#ok<AGROW>
                    if ~isempty(spec.exposure) && ~isnan(spec.exposure(n))
                        value = sprintf('%.10g', spec.exposure(n));
                        if isfield(spec, 'rawExposure') && ~isempty(spec.rawExposure{n})
                            value = spec.rawExposure{n};
                        end
                        lines{end + 1} = sprintf('Exposure%d: %s', n, value); %#ok<AGROW>
                    end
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
