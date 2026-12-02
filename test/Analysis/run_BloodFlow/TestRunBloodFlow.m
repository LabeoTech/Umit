classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestRunBloodFlow < matlab.unittest.TestCase
    %TESTRUNBLOODFLOW Unit tests for run_BloodFlow.
    %
    % Uses the real fixture folder:
    %   Analysis/TestingData_speckle

    properties
        FixtureFolder = ''
        TempFolder = ''
    end

    properties (TestParameter)
        sType = {'Spatial', 'Temporal'}
        kernelSize = {3, 5, 7}
    end

    methods (TestMethodSetup)
        function setup(testCase)
            thisFile = which(class(testCase));
            testRoot = fileparts(thisFile);
            analysisRoot = fileparts(testRoot);
            testCase.FixtureFolder = fullfile(analysisRoot, 'TestingData_speckle');

            testCase.assumeTrue(isfolder(testCase.FixtureFolder), ...
                sprintf('Fixture folder not found: %s', testCase.FixtureFolder));

            testCase.TempFolder = fullfile(tempdir, ...
                ['TestRunBloodFlow_' char(java.util.UUID.randomUUID)]);
            mkdir(testCase.TempFolder);

            copyfile(fullfile(testCase.FixtureFolder, 'speckle.dat'), ...
                fullfile(testCase.TempFolder, 'speckle.dat'));
            copyfile(fullfile(testCase.FixtureFolder, 'AcqInfos.mat'), ...
                fullfile(testCase.TempFolder, 'AcqInfos.mat'));
        end
    end

    methods (TestMethodTeardown)
        function teardown(testCase)
            if ~isempty(testCase.TempFolder) && isfolder(testCase.TempFolder)
                rmdir(testCase.TempFolder, 's');
            end
        end
    end

    methods (Test)
        function testPipelineInfo(testCase)
            info = run_BloodFlow('pipelineInfo');

            testCase.verifyTrue(isstruct(info) && isscalar(info));
            testCase.verifyTrue(isfield(info, 'inputs'));
            testCase.verifyTrue(isfield(info, 'outputs'));

            dataInput = info.inputs(strcmp({info.inputs.name}, 'data'));
            testCase.verifyTrue(dataInput.supportsFile);
            testCase.verifyEqual(dataInput.dataMode, 'file');
        end

        function testPipelineInfoParameterTypesAreDialogSupported(testCase)
            % PipelineManager.buildParameterDialog only renders these types;
            % any other type (e.g. 'double') errors and hides the control.
            info = run_BloodFlow('pipelineInfo');
            names = {info.parameters.name};
            testCase.verifyEqual(sort(names), ...
                sort({'sType', 'ExposureMsec', 'KernelSize', 'bNormalize', 'BaselineCutoffHz'}));
            for k = 1:numel(info.parameters)
                testCase.verifyTrue(ismember(lower(info.parameters(k).type), ...
                    {'logical', 'numeric', 'char'}), ...
                    sprintf('Parameter "%s" has type "%s".', ...
                    info.parameters(k).name, info.parameters(k).type));
            end
            kernel = info.parameters(strcmp(names, 'KernelSize'));
            testCase.verifyEqual(kernel.type, 'numeric');
            testCase.verifyEqual(kernel.default, 5);
            baseline = info.parameters(strcmp(names, 'BaselineCutoffHz'));
            testCase.verifyEqual(baseline.type, 'numeric');
            testCase.verifyEqual(baseline.default, 1/120);
            testCase.verifyEqual(info.version, '3.0.0');
        end

        function testExposureAcceptsNumericText(testCase)
            % The dialog edits the mixed 'auto'/number ExposureMsec in a text
            % field, so a typed number arrives as char.
            outText = iFlow(testCase, 'ExposureMsec', '2');
            outNum = iFlow(testCase, 'ExposureMsec', 2);
            testCase.verifyEqual(outText, outNum);

            testCase.verifyError( ...
                @() run_BloodFlow(testCase.TempFolder, 'speckle.dat', 'ExposureMsec', 'abc'), ...
                'MATLAB:InputParser:ArgumentFailedValidation');
        end

        function testMatchesFormula(testCase, sType, kernelSize)
            datFile = fullfile(testCase.TempFolder, 'speckle.dat');
            dat = loadData(datFile);
            md = loadMetaData(datFile);
            T = double(md.exposureMsec) / 1000;   % the file's own (speckle) exposure

            out = iFlow(testCase, 'sType', sType, 'KernelSize', kernelSize);

            testCase.verifyClass(out, 'single');
            testCase.verifySize(out, size(dat));

            % Exact reference: explicit std / mean over each symmetric-padded
            % window (the same window for both) at sampled voxels, including
            % first/last frames and image borders. Dividing the intensity by
            % its recording mean does not change K = std / mean.
            [ny, nx, nt] = size(dat);
            I = double(dat) ./ mean(double(dat), 3, 'omitnan');
            h = (kernelSize - 1) / 2;
            disk = fspecial('disk', h) > 0;
            % Interior, border, and first/last-frame voxels (coordinates scaled
            % by 1/4 when the speckle fixture was binned to 128 x 128 in .dat
            % header Phase 5a).
            samples = [1 1 1; ny nx nt; 50 50 300; 96 5 1; ...
                88 101 nt; 2 nx-1 2; ny 3 nt-1];
            for k = 1:size(samples, 1)
                y = samples(k, 1); x = samples(k, 2); t = samples(k, 3);
                if strcmpi(sType, 'Spatial')
                    frame = padarray(I(:, :, t), [h h], 'symmetric');
                    win = frame(y:y+2*h, x:x+2*h);
                    kExact = std(win(disk)) / mean(win(disk));
                else
                    trace = padarray(squeeze(I(y, x, :)), h, 'symmetric');
                    win = trace(t:t+2*h);
                    kExact = std(win) / mean(win);
                end
                expected = single(1 / (T * kExact^2));
                testCase.verifyEqual(out(y, x, t), expected, 'RelTol', single(1e-5), ...
                    sprintf('Voxel (%d,%d,%d)', y, x, t));
            end
        end

        function testWritesAHeaderedYXTFile(testCase, sType)
            datFile = fullfile(testCase.TempFolder, 'speckle.dat');

            outFile = run_BloodFlow(testCase.TempFolder, 'speckle.dat', 'sType', sType, ...
                'KernelSize', 7);

            testCase.verifyEqual(outFile, fullfile(testCase.TempFolder, 'BloodFlow.dat'));
            testCase.verifyTrue(isfile(outFile));
            testCase.verifyFalse(isfile(fullfile(testCase.TempFolder, 'BloodFlow_compute.dat')));
            outInfo = loadMetaData(outFile);
            inInfo = loadMetaData(datFile);
            testCase.verifyEqual(outInfo.dimNames, {'Y','X','T'});
            testCase.verifyEqual(outInfo.dimSizes, inInfo.dimSizes);
            testCase.verifyEqual(outInfo.dataClass, 'single');
            testCase.verifyEqual(outInfo.frameRateHz, inInfo.frameRateHz);
        end

        function testForcedMultiChunkMatchesSingleChunk(testCase, sType)
            % The memory mock forces many chunks (temporal slabs for Spatial,
            % X slabs for Temporal); the result must equal the one-chunk run,
            % with a non-default window to exercise chunk borders.
            testCase.assumeEqual(computer, 'PCWIN64', ...
                'Chunk forcing relies on shadowing the PCWIN64 memory() built-in.');
            % 0.0125 Hz is the shortest baseline cutoff the 120.6 s fixture
            % supports without being raised (1.5 periods = 120 s).
            expected = iFlow(testCase, 'sType', sType, 'KernelSize', 7);
            expectedNorm = iFlow(testCase, 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0);
            expectedBase = iFlow(testCase, 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0.0125);

            projectRoot = extractBefore(mfilename('fullpath'), [filesep 'test' filesep]);
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                projectRoot, 'test', 'subFunc', 'calculateMaxChunkSize', 'mocks')));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_MODE', 'fixed'));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_TOTAL', '10000000'));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_AVAILABLE', '5000000'));
            info = loadMetaData(fullfile(testCase.TempFolder, 'speckle.dat'));
            totalBytes = prod(double(info.dimSizes)) * 4;
            testCase.assertGreaterThan(calculateMaxChunkSize(totalBytes, 24, .15), 1, ...
                'The fixture must force more than one chunk.');

            actual = iFlow(testCase, 'sType', sType, 'KernelSize', 7);
            actualNorm = iFlow(testCase, 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0);
            actualBase = iFlow(testCase, 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0.0125);

            testCase.verifyEqual(actual, expected, 'RelTol', single(1e-4));
            testCase.verifyEqual(actualNorm, expectedNorm, 'RelTol', single(1e-4));
            % The baseline of a pixel does not depend on how X is slabbed.
            testCase.verifyEqual(actualBase, expectedBase, 'RelTol', single(1e-4));
        end

        function testNormalizeWithZeroCutoffDividesByTemporalMean(testCase, sType)
            dat = loadData(fullfile(testCase.TempFolder, 'speckle.dat'));

            raw = iFlow(testCase, 'sType', sType);
            out = iFlow(testCase, 'sType', sType, 'bNormalize', true, ...
                'BaselineCutoffHz', 0);

            expected = single(double(raw) ./ mean(double(raw), 3, 'omitnan'));
            testCase.verifyClass(out, 'single');
            testCase.verifySize(out, size(dat));
            testCase.verifyEqual(out, expected, 'RelTol', single(1e-6));

            pixelMean = mean(double(out), 3, 'omitnan');
            pixelMean = pixelMean(isfinite(pixelMean));
            testCase.verifyEqual(pixelMean, ones(size(pixelMean)), 'AbsTol', 1e-5);
        end

        function testExposureOverrideScalesFlow(testCase)
            out1 = iFlow(testCase, 'ExposureMsec', 1);
            out2 = iFlow(testCase, 'ExposureMsec', 2);

            testCase.verifyEqual(out2, out1 / 2, 'RelTol', single(1e-5));
        end

        function testDefaultSpatialKernelIsTheFivePixelDisk(testCase)
            % The default spatial window is the 5 x 5 disk of SpeckleMapping
            % (corners excluded), not a full square. K is its std divided
            % by its mean, both over that window (std from STDFILT here, an
            % implementation independent of the one under test).
            dat = loadData(fullfile(testCase.TempFolder, 'speckle.dat'));
            out = iFlow(testCase, 'sType', 'Spatial');
            ref = iFlow(testCase, 'sType', 'Spatial', 'KernelSize', 5);
            testCase.verifyEqual(out, ref);

            nhood = fspecial('disk', 2) > 0;
            n = double(dat(:, :, 1)) ./ mean(double(dat), 3, 'omitnan') - 1;
            K = stdfilt(n, nhood) ./ (1 + imfilter(n, nhood / nnz(nhood), 'symmetric'));
            T = double(loadMetaData(fullfile(testCase.TempFolder, 'speckle.dat')) ...
                .exposureMsec) / 1000;   % the file's own (speckle) exposure
            testCase.verifyEqual(out(:, :, 1), single(1 ./ (T .* K.^2)), ...
                'RelTol', single(1e-5));
        end

        function testKIsImmuneToSlowIlluminationGain(testCase, sType)
            % An illumination gain (laser warm-up) cancels in std / mean over
            % the same window: flow must not follow it. With a denominator
            % that is the recording mean, flow would change by 1/g^2 (about
            % 4% for a +-2% gain). A step gain keeps the gain constant inside
            % every window except the few that straddle the step (a gain
            % ramp inside a window acts as a trend and is not cancelled).
            % Synthetic stationary speckle: every pixel has the same
            % statistics, so the per-pixel recording means that remove the
            % static structure differ only by sampling noise.
            rng(41);
            fs = 10;  nT = 2000;  half = nT / 2;
            dat = 100 * (1 + 0.05 * randn(12, 14, nT));
            gain = ones(1, 1, nT);
            gain(1:half) = 0.98;
            gain(half + 1:end) = 1.02;
            writeTestDat(fullfile(testCase.TempFolder, 'plain.dat'), single(dat), fs, 5);
            writeTestDat(fullfile(testCase.TempFolder, 'gain.dat'), single(dat .* gain), fs, 5);

            base = iFlowOf(testCase, 'plain.dat', 'sType', sType, 'KernelSize', 7);
            gained = iFlowOf(testCase, 'gain.dat', 'sType', sType, 'KernelSize', 7);

            % Windows entirely inside the image, away from the step.
            ratio = squeeze(median(reshape(gained(4:9, 4:11, :) ./ base(4:9, 4:11, :), [], nT), 1));
            away = [1:half - 4, half + 5:nT];
            testCase.verifyEqual(ratio(away), ones(size(ratio(away)), 'like', ratio), ...
                'AbsTol', single(5e-3));
        end

        function testConstantWindowGivesNaN(testCase, sType)
            % A window with no variance (dead or saturated pixels) has K = 0:
            % NaN flow, never a huge value from rounding noise. Everything
            % else stays finite, with or without the baseline normalization.
            rng(3);
            data = 100 + 10 * rand(12, 14, 60, 'single');
            data(1:5, 1:5, :) = 100;
            writeTestDat(fullfile(testCase.TempFolder, 'const.dat'), data, 10, 5);

            out = iFlowOf(testCase, 'const.dat', 'sType', sType, 'KernelSize', 3);
            testCase.verifyTrue(all(isnan(out(2:4, 2:4, :)), 'all'));
            testCase.verifyTrue(all(isfinite(out(8:12, 8:14, :)), 'all'));
            testCase.verifyFalse(any(isinf(out), 'all'));

            % The baseline normalization keeps every NaN and adds no Inf. (It
            % may add a few NaN at the very ends of such a short, noisy
            % record, where a baseline estimate can fall to zero.)
            norm = iFlowOf(testCase, 'const.dat', 'sType', sType, 'KernelSize', 3, ...
                'bNormalize', true, 'BaselineCutoffHz', 0.25);
            testCase.verifyTrue(all(isnan(norm(isnan(out)))));
            testCase.verifyFalse(any(isinf(norm), 'all'));
        end

        function testBaselineRemovesSlowDriftAndMatchesFullRateFilter(testCase, sType)
            % Synthetic recording whose speckle contrast (so flow) drifts
            % slowly: s(t) from 0.04 to 0.08 gives a flow ratio of 4.
            rng(11);
            fs = 5;  nT = 2500;  cutoff = 1/120;
            s = reshape(linspace(0.04, 0.08, nT), 1, 1, []);
            data = single(100 * (1 + s .* randn(12, 14, nT)));
            writeTestDat(fullfile(testCase.TempFolder, 'drift.dat'), data, fs, 5);

            raw = iFlowOf(testCase, 'drift.dat', 'sType', sType, 'KernelSize', 7);
            nrm = iFlowOf(testCase, 'drift.dat', 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', cutoff);
            byMean = iFlowOf(testCase, 'drift.dat', 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0);

            % Windows entirely inside the image (no replicated samples).
            rows = 4:9;  cols = 4:11;
            trace = @(a) movmean(squeeze(mean(double(a(rows, cols, :)), [1 2])), 100);
            mid = round(0.2 * nT):round(0.8 * nT);
            tBase = trace(nrm);  tMean = trace(byMean);
            testCase.verifyLessThan(max(abs(tBase(mid) - 1)), 0.1, ...
                'the low-passed baseline must follow the drift');
            testCase.verifyGreaterThan(max(abs(tMean(mid) - 1)), 0.3, ...
                'the recording mean cannot follow the drift');

            % The baseline is computed on a block-averaged copy of the time
            % course; against the full-rate documented recipe it differs
            % only by the estimation noise of the baseline of a single
            % noisy pixel (largest in the first and last 30 s).
            Z = double(reshape(raw(rows, cols, :), [], nT)).';
            expected = Z ./ iReferenceBaseline(Z, cutoff, fs);
            actual = double(reshape(nrm(rows, cols, :), [], nT)).';
            relDiff = abs(actual ./ expected - 1);
            testCase.verifyLessThan(median(relDiff, 'all', 'omitnan'), 2e-3);
            inner = relDiff(301:2200, :);
            testCase.verifyLessThan(prctile(inner(:), 99), 1.5e-2);
        end

        function testBaselineWithoutDecimationMatchesFilterExactly(testCase, sType)
            % 1.5 Hz data with a 0.005 Hz cutoff leaves no room to decimate:
            % the frame-rate series is filtered directly, so the output
            % equals the documented recipe (clip, odd reflection about the
            % edge mean, zero-phase 4th-order Butterworth) to single
            % precision.
            rng(21);
            fs = 1.5;  nT = 900;  cutoff = 0.005;
            s = reshape(linspace(0.04, 0.07, nT), 1, 1, []);
            writeTestDat(fullfile(testCase.TempFolder, 'fullrate.dat'), ...
                single(100 * (1 + s .* randn(12, 14, nT))), fs, 5);

            raw = iFlowOf(testCase, 'fullrate.dat', 'sType', sType, 'KernelSize', 7);
            nrm = iFlowOf(testCase, 'fullrate.dat', 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', cutoff);

            rows = 4:9;  cols = 4:11;
            Z = double(reshape(raw(rows, cols, :), [], nT)).';
            expected = Z ./ iReferenceBaseline(Z, cutoff, fs);
            actual = double(reshape(nrm(rows, cols, :), [], nT)).';
            testCase.verifyEqual(actual, expected, 'RelTol', 1e-5);
        end

        function testBaselineIsNotRaisedByAnIsolatedOutlier(testCase)
            % One frame with almost no variance makes 1/K^2 huge. It must
            % stay in the output, but not raise the baseline of the frames
            % around it (a raw low-pass would lift it by orders of magnitude
            % and flatten the normalized flow of the next minute to ~0).
            rng(31);
            fs = 5;  nT = 1500;  spike = 700;
            data = single(100 * (1 + 0.05 * randn(12, 14, nT)));
            pixelMean = mean(data, 3);
            data(2:11, 2:13, spike) = pixelMean(2:11, 2:13) .* (1 + 1e-5 * randn(10, 12, 'single'));
            writeTestDat(fullfile(testCase.TempFolder, 'spike.dat'), data, fs, 5);

            nrm = iFlowOf(testCase, 'spike.dat', 'sType', 'Spatial', 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 1/120);
            around = [500:spike - 1, spike + 1:900];
            centre = squeeze(nrm(6, 7, :));
            testCase.verifyGreaterThan(median(centre(around)), 0.9);
            testCase.verifyLessThan(median(centre(around)), 1.1);
            testCase.verifyGreaterThan(centre(spike), 1e3, 'the output is not clipped');
        end

        function testShortRecordingRaisesBaselineCutoff(testCase)
            % The 603-frame, 5 Hz fixture lasts 120.6 s: shorter than 1.5
            % periods of the default 120 s baseline.
            testCase.verifyWarning( ...
                @() run_BloodFlow(testCase.TempFolder, 'speckle.dat', 'bNormalize', true), ...
                'Umitoolbox:run_BloodFlow:BaselineCutoffRaised');
            testCase.verifyWarningFree( ...
                @() run_BloodFlow(testCase.TempFolder, 'speckle.dat', 'bNormalize', true, ...
                'BaselineCutoffHz', 0.0125));
            % Without bNormalize the cutoff is never examined, even an
            % unusable one.
            testCase.verifyWarningFree( ...
                @() run_BloodFlow(testCase.TempFolder, 'speckle.dat', 'BaselineCutoffHz', 100));
        end

        function testInvalidBaselineCutoffErrors(testCase)
            % The fixture runs at 5 Hz: Nyquist is 2.5 Hz.
            testCase.verifyError( ...
                @() run_BloodFlow(testCase.TempFolder, 'speckle.dat', 'bNormalize', true, ...
                'BaselineCutoffHz', 3), 'Umitoolbox:run_BloodFlow:InvalidCutoff');
            for bad = {-1, 'a', [1 2], NaN, Inf}
                testCase.verifyError( ...
                    @() run_BloodFlow(testCase.TempFolder, 'speckle.dat', ...
                    'BaselineCutoffHz', bad{1}), ...
                    'MATLAB:InputParser:ArgumentFailedValidation');
            end
        end

        function testInvalidKernelSizeErrors(testCase)
            for badSize = {1, 4, 0, -3, 2.5, [3 3], '5'}
                testCase.verifyError( ...
                    @() run_BloodFlow(testCase.TempFolder, 'speckle.dat', ...
                    'KernelSize', badSize{1}), ...
                    'MATLAB:InputParser:ArgumentFailedValidation');
            end
        end

        function testMissingFileInputErrors(testCase)
            delete(fullfile(testCase.TempFolder, 'speckle.dat'));

            testCase.verifyError( ...
                @() run_BloodFlow(testCase.TempFolder, 'speckle.dat'), ...
                'Umitoolbox:run_BloodFlow:FileNotFound');
        end

        function testRejectsUnsupportedInputs(testCase)
            sv = testCase.TempFolder;

            % Arrays are not an input form.
            testCase.verifyError(@() run_BloodFlow(sv, rand(6, 5, 20, 'single')), ...
                'Umitoolbox:run_BloodFlow:UnsupportedInputType');

            % Other extensions.
            testCase.verifyError(@() run_BloodFlow(sv, 'speckle.tif'), ...
                'Umitoolbox:run_BloodFlow:UnsupportedInputFile');

            % Layouts other than Y-X-T.
            layouts = {{'Y','X','T','E'}, [6 5 4 2]; {'Y','X','E'}, [6 5 3]; {'Y','X'}, [6 5]};
            for k = 1:size(layouts, 1)
                f = fullfile(sv, 'layout.dat');
                writeTestDat(f, rand([layouts{k, 2}, 1], 'single'), 10, 5, ...
                    'DimNames', layouts{k, 1});
                before = dir(sv);
                testCase.verifyError(@() run_BloodFlow(sv, f), ...
                    'Umitoolbox:run_BloodFlow:unsupportedLayout');
                testCase.verifyEqual(numel(dir(sv)), numel(before), ...
                    'no output may be written for a refused input');
            end
        end
    end
end

function out = iFlow(testCase, varargin)
%IFLOW Run run_BloodFlow on the fixture file and return its output values.
out = iFlowOf(testCase, 'speckle.dat', varargin{:});
end

function out = iFlowOf(testCase, fileName, varargin)
%IFLOWOF Run run_BloodFlow on a file of the temporary folder; return its output values.
outFile = run_BloodFlow(testCase.TempFolder, fileName, varargin{:});
out = loadData(outFile);
end

function B = iReferenceBaseline(Z, cutoff, fs)
%IREFERENCEBASELINE Full-rate reference of the documented baseline (Z is T x pixels).
%
% Samples above 10 x the pixel median are clipped; the ends are extended by
% an odd reflection of one period about the mean of the first/last 5% of a
% period; 4th-order Butterworth, zero phase.
Z = min(Z, 10 * median(Z, 1));
period = round(fs / cutoff);
nEdge = max(1, round(0.05 * period));
Zp = [2 * mean(Z(1:nEdge, :), 1) - flipud(Z(2:period + 1, :)); ...
      Z; ...
      2 * mean(Z(end - nEdge + 1:end, :), 1) - flipud(Z(end - period:end - 1, :))];
filt = design(fdesign.lowpass('N,F3dB', 4, cutoff, fs), 'butter');
Bp = filtfilt(filt.sosMatrix, filt.ScaleValues, Zp);
B = Bp(period + 1:period + size(Z, 1), :);
B(B <= 0) = NaN;
end
