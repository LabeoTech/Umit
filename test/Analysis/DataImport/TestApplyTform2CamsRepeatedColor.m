classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestApplyTform2CamsRepeatedColor < matlab.unittest.TestCase
    %TESTAPPLYTFORM2CAMSREPEATEDCOLOR Repeated colors on camera 2.
    %
    %   A color repeated within a camera sequence has one IlluminationN
    %   entry per slot but a single channel .dat file. applyTform2Cams must
    %   transform that file once: transforming it once per entry shifts the
    %   data by the transform several times, with no error.
    %
    %   The frame is non-square (Y ~= X) and every channel has its own bright
    %   column, so a double shift, a wrong file or a transposition changes
    %   the result.

    properties (Constant)
        FrameSize = [8, 12]     % [Y X]
        ShiftX = 2              % pixels added to X by the test transform
    end

    methods (Test)
        function repeatedColorOnCamera2IsTransformedOnce(testCase)
            cam2 = {'Fluo #1 475 nm', 'Fluo #1 475 nm', 'Speckle'};
            folder = testCase.writeFolder({'Red', 'Green'}, cam2);

            [status, warnmsg] = testCase.apply(folder);

            testCase.verifyTrue(status, warnmsg);
            testCase.verifyEqual(testCase.brightColumn(folder, 'fluo_475.dat'), 3 + testCase.ShiftX, ...
                'The repeated channel is shifted once, not once per slot.');
            testCase.verifyEqual(testCase.brightColumn(folder, 'speckle.dat'), 5 + testCase.ShiftX, ...
                'A channel that is not repeated is shifted once.');
        end

        function colorRepeatedThreeTimesIsTransformedOnce(testCase)
            cam2 = {'Speckle', 'Fluo #1 475 nm', 'Speckle', 'Speckle'};
            folder = testCase.writeFolder({'Red', 'Green', 'Amber', 'Green'}, cam2);

            [status, warnmsg] = testCase.apply(folder);

            testCase.verifyTrue(status, warnmsg);
            testCase.verifyEqual(testCase.brightColumn(folder, 'speckle.dat'), 5 + testCase.ShiftX);
            testCase.verifyEqual(testCase.brightColumn(folder, 'fluo_475.dat'), 3 + testCase.ShiftX);
        end

        function repeatedColorOnCamera1LeavesCamera1Untouched(testCase)
            folder = testCase.writeFolder({'Red', 'Green', 'Red'}, {'Fluo #1 475 nm', 'Speckle'});

            [status, warnmsg] = testCase.apply(folder);

            testCase.verifyTrue(status, warnmsg);
            testCase.verifyEqual(testCase.brightColumn(folder, 'red.dat'), 1, ...
                'Camera 1 files are never transformed.');
            testCase.verifyEqual(testCase.brightColumn(folder, 'fluo_475.dat'), 3 + testCase.ShiftX);
        end

        function repeatedColorWithBlankIsTransformedOnce(testCase)
            cam2 = {'Fluo #1 475 nm', 'blank', 'Fluo #1 475 nm', 'Speckle'};
            folder = testCase.writeFolder({'Red', 'Green', 'blank', 'blank'}, cam2);

            [status, warnmsg] = testCase.apply(folder);

            testCase.verifyTrue(status, warnmsg);
            testCase.verifyEqual(testCase.brightColumn(folder, 'fluo_475.dat'), 3 + testCase.ShiftX);
            testCase.verifyFalse(isfile(fullfile(folder, 'blank.dat')));
        end

        function ramSafeModeTransformsRepeatedColorOnce(testCase)
            cam2 = {'Fluo #1 475 nm', 'Fluo #1 475 nm'};
            folder = testCase.writeFolder({'Red', 'Green'}, cam2);

            [status, warnmsg] = testCase.apply(folder, true);

            testCase.verifyTrue(status, warnmsg);
            testCase.verifyEqual(testCase.brightColumn(folder, 'fluo_475.dat'), 3 + testCase.ShiftX);
        end
    end

    methods (Access = private)
        function [status, warnmsg] = apply(testCase, folder, ramSafe)
            if nargin < 3, ramSafe = false; end
            tform = affine2d([1 0 0; 0 1 0; testCase.ShiftX 0 1]);
            tformInfo = struct('Binning', 2, 'BinningSpatial', 1, 'Rotation', 0, ...
                'X_Offset', 0, 'Y_Offset', 0);
            [status, warnmsg] = applyTform2Cams(folder, tform, tformInfo, ramSafe);
        end

        function folder = writeFolder(testCase, cam1, cam2)
            %WRITEFOLDER Classified dual-camera folder: AcqInfos.mat + one .dat
            %   per non-blank channel. Slots are numbered across both cameras,
            %   like info.txt. Each channel has a bright column at its own X
            %   (red 1, fluo 3, speckle 5, others 7), 2 frames.
            folder = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            sz = testCase.FrameSize;
            AcqInfoStream = struct('Width', sz(2), 'Height', sz(1), 'FrameRateHz', 1, ...
                'MultiCam', 1, 'Binning', 2, 'BinningSpatial', 1);
            n = 0;
            cams = {cam1, cam2};
            for cam = 1:2
                for s = 1:numel(cams{cam})
                    n = n + 1;
                    AcqInfoStream.(sprintf('Illumination%d', n)) = struct( ...
                        'Color', cams{cam}{s}, 'CamIdx', cam, 'FrameIdx', s - 1);
                    if strcmpi(strtrim(cams{cam}{s}), 'blank'), continue, end
                    [file, column] = testCase.channelOf(cams{cam}{s});
                    path = fullfile(folder, file);
                    if ~isfile(path)
                        img = zeros([sz 2], 'single');
                        img(:, column, :) = 1;
                        writeTestDat(path, img, 1);
                    end
                end
            end
            save(fullfile(folder, 'AcqInfos.mat'), 'AcqInfoStream');
        end

        function col = brightColumn(~, folder, file)
            data = loadData(fullfile(folder, file));
            [~, col] = max(sum(data(:, :, 1), 1));
        end

        function [file, column] = channelOf(~, color)
            c = lower(color);
            if contains(c, 'red')
                file = 'red.dat'; column = 1;
            elseif contains(c, 'fluo')
                file = 'fluo_475.dat'; column = 3;
            elseif contains(c, 'speckle')
                file = 'speckle.dat'; column = 5;
            elseif contains(c, 'amber')
                file = 'yellow.dat'; column = 7;
            else
                file = 'green.dat'; column = 7;
            end
        end
    end
end
