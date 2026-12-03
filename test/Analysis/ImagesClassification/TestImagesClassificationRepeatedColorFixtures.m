classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestImagesClassificationRepeatedColorFixtures < matlab.unittest.TestCase
    %TESTIMAGESCLASSIFICATIONREPEATEDCOLORFIXTURES Repeated colors on real recordings.
    %
    %   Ten real OiS200 acquisitions (test/Analysis/TestingData_repeated_colors,
    %   see its README.txt) with a color repeated in one, two or three slots of
    %   the cycle, with and without blank slots, evenly or unevenly spaced.
    %   The importer must give every channel the right frames, length, frame
    %   rate, exposure and file size, and must warn exactly for the channels
    %   whose repeats are not evenly spaced. HemoCorrection and HemoCompute
    %   must keep a well-formed timeline on these inputs.
    %
    %   The scene is static, so frame CONTENT is checked against the raw file
    %   (each .dat frame must equal the raw frame it comes from), not against
    %   signal values.

    properties (Constant)
        Y = 96          % frame height of the fixtures (hardware ROI)
        X = 128         % frame width
    end

    properties (TestParameter)
        fixture = struct( ...
            'P01_RGF', 'P01_RGF', 'P02_RGFF', 'P02_RGFF', 'P03_RGRF', 'P03_RGRF', ...
            'P04_RRGF', 'P04_RRGF', 'P05_RGFRGF', 'P05_RGFRGF', 'P06_RGRGF', 'P06_RGRGF', ...
            'P07_RGFFB', 'P07_RGFFB', 'P08_RGFBRGFB', 'P08_RGFBRGFB', ...
            'P09_RAGRAG', 'P09_RAGRAG', 'P10_RAGRB', 'P10_RAGRB')
        % Fluorescence correction: fluo faster than the references (P02, P07),
        % references faster than fluo (P03, P04, P06), all at the same rate (P08).
        correctionFixture = struct( ...
            'P02_RGFF', 'P02_RGFF', 'P03_RGRF', 'P03_RGRF', 'P04_RRGF', 'P04_RRGF', ...
            'P06_RGRGF', 'P06_RGRGF', 'P07_RGFFB', 'P07_RGFFB', 'P08_RGFBRGFB', 'P08_RGFBRGFB')
        % Hemodynamics: red faster than green (P03, P04, P10), blanks (P07, P10),
        % three colors at one rate (P09).
        hemoFixture = struct( ...
            'P03_RGRF', 'P03_RGRF', 'P04_RRGF', 'P04_RRGF', 'P07_RGFFB', 'P07_RGFFB', ...
            'P09_RAGRAG', 'P09_RAGRAG', 'P10_RAGRB', 'P10_RAGRB')
    end

    methods (Test)
        function importMatchesTheRecording(testCase, fixture)
            raw = testCase.fixtureFolder(fixture);
            spec = testCase.describe(raw, fixture);
            [saveFolder, printed] = testCase.importFixture(raw);

            % Warning: exactly the channels with unevenly spaced repeats.
            tokens = regexp(printed, 'Repeated illumination channel "([^"]+)"', 'tokens');
            warned = unique(cellfun(@(t) t{1}, tokens, 'UniformOutput', false));
            testCase.verifyEqual(strjoin(sort(warned), ','), ...
                strjoin(testCase.expectedUnevenTags(fixture), ','), ...
                'Channels warned about as unevenly spaced.');

            % Channel files: one per non-blank color.
            expectedTags = unique(arrayfun(@(l) testCase.tagOf(l), spec.letters(spec.saved), ...
                'UniformOutput', false));
            written = dir(fullfile(saveFolder, '*.dat'));
            testCase.verifyEqual(sort(erase({written.name}, '.dat')), sort(expectedTags), ...
                'Only the non-blank colors are written.');

            S = load(fullfile(saveFolder, 'AcqInfos.mat'), 'AcqInfoStream');
            acq = S.AcqInfoStream;
            testCase.verifyEqual(acq.FrameRateHz, spec.fps, 'AcqInfos keeps the raw FrameRateHz.');
            for slot = 1:numel(spec.letters)
                testCase.verifyEqual(acq.(sprintf('Illumination%d', slot)).Exposure, ...
                    testCase.exposureOf(spec.letters(slot)), ...
                    sprintf('AcqInfos Illumination%d.Exposure', slot));
            end

            rawFile = fullfile(raw, 'img_00000.bin');
            for iTag = 1:numel(expectedTags)
                tag = expectedTags{iTag};
                letter = spec.letters(find(arrayfun(@(l) strcmp(testCase.tagOf(l), tag), ...
                    spec.letters), 1));
                slotsOfTag = find(arrayfun(@(l) strcmp(testCase.tagOf(l), tag), spec.letters));
                repeats = numel(slotsOfTag);
                file = fullfile(saveFolder, [tag '.dat']);
                hdr = readDatHeader(file);
                T = spec.nCycles * repeats;

                testCase.verifyEqual(hdr.dimSizes, [testCase.Y testCase.X T], [tag ' dimensions']);
                testCase.verifyEqual(dir(file).bytes, 512 + 4 * testCase.Y * testCase.X * T, ...
                    [tag ' file size = 512-byte header + single frames']);
                testCase.verifyEqual(double(hdr.frameRateHz), spec.fps * repeats / spec.nSlots, ...
                    'RelTol', 1e-6, [tag ' frame rate = FrameRateHz x repeats / slots']);
                testCase.verifyEqual(hdr.exposureMsec, testCase.exposureOf(letter), ...
                    'AbsTol', 1e-6, [tag ' exposure']);

                entry = acq.ImportedChannels(strcmp({acq.ImportedChannels.DatFile}, [tag '.dat']));
                testCase.assertNumElements(entry, 1, tag);
                testCase.verifyEqual(entry.Length, T, [tag ' ImportedChannels length']);
                testCase.verifyEqual(entry.ExposureMsec, testCase.exposureOf(letter), 'AbsTol', 1e-6);
                testCase.verifyEqual(entry.FrameRateHz, double(hdr.frameRateHz), 'RelTol', 1e-6);

                % Content: .dat frame t = cycle c, repeat j  <->  raw frame
                % c * nSaved + position of that slot among the saved slots.
                data = loadData(file);
                for t = 1:T
                    [c, j] = deal(floor((t - 1) / repeats), mod(t - 1, repeats) + 1);
                    rawIndex = c * spec.nSaved + find(spec.saved == slotsOfTag(j)) - 1;
                    expected = testCase.readRawFrame(rawFile, rawIndex);
                    if ~isequal(data(:, :, t), expected)
                        testCase.verifyFail(sprintf('%s frame %d is not raw frame %d', tag, t, rawIndex));
                        break
                    end
                end
            end
        end

        function hemoCorrectionKeepsTheFluorescenceTimeline(testCase, correctionFixture)
            saveFolder = testCase.importFixture(testCase.fixtureFolder(correctionFixture));
            fluoFile = fullfile(saveFolder, 'fluo_475.dat');
            fluo = readDatHeader(fluoFile);

            algorithms = { ...
                {'Algorithm', 'LinearRegression', 'Red', true, 'Green', true, 'Amber', false}, ...
                {'Algorithm', 'Ratiometric', 'Red', true, 'Green', false, 'Amber', false}};
            for k = 1:numel(algorithms)
                out = HemoCorrection(fluoFile, saveFolder, algorithms{k}{:});
                outHdr = readDatHeader(fullfile(saveFolder, char(out)));
                testCase.verifyEqual(outHdr.dimSizes, fluo.dimSizes, ...
                    sprintf('%s output has the fluorescence shape', algorithms{k}{2}));
                testCase.verifyEqual(double(outHdr.frameRateHz), double(fluo.frameRateHz), ...
                    'RelTol', 1e-6, 'Output keeps the fluorescence frame rate.');
                testCase.verifyTrue(all(isfinite(loadData(fullfile(saveFolder, char(out)))), 'all'), ...
                    'Corrected data are finite.');
            end
        end

        function hemoComputeUsesTheSlowestChannelTimeline(testCase, hemoFixture)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                'Umitoolbox:HemoCompute:NormalizationSmoothingSkipped'));
            saveFolder = testCase.importFixture(testCase.fixtureFolder(hemoFixture));
            testCase.bindRig(saveFolder);

            sets = {{'red', 'green'}};
            if isfile(fullfile(saveFolder, 'yellow.dat'))
                sets{end + 1} = {'red', 'green', 'yellow'};
            end
            for k = 1:numel(sets)
                tags = sets{k};
                rates = zeros(1, numel(tags));
                lengths = zeros(1, numel(tags));
                for iTag = 1:numel(tags)
                    h = readDatHeader(fullfile(saveFolder, [tags{iTag} '.dat']));
                    rates(iTag) = double(h.frameRateHz);
                    lengths(iTag) = h.dimSizes(3);
                end
                [slowest, idx] = min(rates);
                T = lengths(idx);

                [hbo, ~] = HemoCompute(saveFolder, 'red.dat', 'Illuminations', tags);
                hdr = readDatHeader(fullfile(saveFolder, char(hbo)));
                testCase.verifyEqual(hdr.dimSizes(3), T, ...
                    sprintf('%s: HbO length is the slowest channel''s', strjoin(tags, '+')));
                testCase.verifyEqual(double(hdr.frameRateHz), slowest, 'RelTol', 1e-6, ...
                    'HbO frame rate is the slowest channel''s.');
                testCase.verifyTrue(all(isfinite(loadData(fullfile(saveFolder, char(hbo)))), 'all'), ...
                    'HbO is finite.');
            end
        end
    end

    methods (Access = private)
        function folder = fixtureFolder(~, name)
            testDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            folder = fullfile(testDir, 'Analysis', 'TestingData_repeated_colors', name);
        end

        function [saveFolder, printed] = importFixture(testCase, raw) %#ok<INUSD>
            saveFolder = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            printed = evalc(['ImagesClassification(raw, saveFolder, ' ...
                '''ApplyRig'', false, ''backupOpts'', ''ERASE'')']);
        end

        function spec = describe(testCase, raw, name)
            %DESCRIBE Cycle, rate and raw frame count of one fixture.
            spec.letters = extractAfter(name, '_');
            spec.nSlots = numel(spec.letters);
            spec.saved = find(spec.letters ~= 'B');
            spec.nSaved = numel(spec.saved);
            txt = fileread(fullfile(raw, 'info.txt'));
            tok = regexp(txt, 'FrameRateHz:\s*([\d.]+)', 'tokens', 'once');
            spec.fps = str2double(tok{1});
            hdr = readRawHeader(fullfile(raw, 'img_00000.bin'));
            testCase.assertEqual([hdr.nx hdr.ny], [testCase.X testCase.Y], 'Fixture frame size.');
            spec.nRaw = hdr.nFrames;
            spec.nCycles = floor(spec.nRaw / spec.nSaved);     % a partial last cycle is dropped
        end

        function img = readRawFrame(testCase, rawFile, k)
            %READRAWFRAME Raw frame k (zero-based) as [Y X] single, x-fastest on disk.
            frameBytes = 24 + testCase.X * testCase.Y * 2;
            fid = fopen(rawFile, 'r');
            cleanup = onCleanup(@() fclose(fid));
            fseek(fid, 20 + k * frameBytes + 24, 'bof');
            img = fread(fid, [testCase.X testCase.Y], 'uint16=>single').';
        end

        function bindRig(~, folder)
            %BINDRIG Bind a plain rig description (built-in spectra) to the folder.
            cameras = struct('index', 1, 'displayName', 'Test Camera', 'manufacturer', '', ...
                'model', 'D1024', 'serialNumber', '', 'spectrumID', 'PF1024');
            illuminations = struct('name', {'red', 'green', 'yellow'}, ...
                'displayName', {'Red', 'Green', 'Yellow'}, 'manufacturer', {'', '', ''}, ...
                'model', {'', '', ''}, 'spectrumID', {'LED_632nm', 'LED_521nm', 'LED_593nm'});
            rigInfo = struct('uuid', 'repeated-color-fixtures-rig', 'rigID', 'RepeatedColorRig', ...
                'displayName', 'Repeated Color Rig', 'modifiedOn', datetime(2026, 12, 3), ...
                'cameras', cameras, 'illuminations', illuminations);
            binding = UMITRigLedger.makeBinding(UMITRigLedger.sourceRigFromRigInfo(rigInfo), ...
                UMITRigLedger.buildOpticsSnapshot(rigInfo), []);
            UMITRigLedger.bind(folder, binding, 'Origin', 'TestRepeatedColorFixtures');
        end

        function tags = expectedUnevenTags(~, name)
            %EXPECTEDUNEVENTAGS Channels whose repeats are not evenly spaced in the cycle.
            %   Gaps are counted in slots of the whole cycle, blanks included.
            switch name
                case 'P02_RGFF',  tags = {'fluo_475'};   % slots 3, 4 of 4: gaps 1/3
                case 'P04_RRGF',  tags = {'red'};        % slots 1, 2 of 4: gaps 1/3
                case 'P06_RGRGF', tags = {'green', 'red'}; % red 1,3 and green 2,4 of 5: gaps 2/3
                case 'P07_RGFFB', tags = {'fluo_475'};   % slots 3, 4 of 5: gaps 1/4
                case 'P10_RAGRB', tags = {'red'};        % slots 1, 4 of 5: gaps 3/2
                otherwise,        tags = {};             % no repeat, or evenly spaced
            end
            tags = sort(tags);
        end

        function tag = tagOf(~, letter)
            switch letter
                case 'R', tag = 'red';
                case 'A', tag = 'yellow';
                case 'G', tag = 'green';
                case 'F', tag = 'fluo_475';
                otherwise, tag = '';
            end
        end

        function ms = exposureOf(~, letter)
            %EXPOSUREOF Exposure (ms) every fixture was recorded with, per color.
            switch letter
                case 'R', ms = 2;
                case 'A', ms = 3;
                case 'G', ms = 4;
                case 'F', ms = 6;
                otherwise, ms = 2.5;   % blank
            end
        end
    end
end

function hdr = readRawHeader(rawFile)
%READRAWHEADER Frame size and whole-frame count of a raw img_*.bin file.
fid = fopen(rawFile, 'r');
cleanup = onCleanup(@() fclose(fid));
h = fread(fid, 5, 'int32');
bytes = dir(rawFile).bytes;
hdr = struct('nx', h(2), 'ny', h(3), 'nFrames', (bytes - 20) / (24 + h(2) * h(3) * 2));
end
