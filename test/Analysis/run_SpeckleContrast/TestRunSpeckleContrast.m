classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestRunSpeckleContrast < matlab.unittest.TestCase
    %TESTRUNSPECKLECONTRAST Unit tests for run_SpeckleContrast.
    %
    % run_SpeckleContrast and run_BloodFlow share one private engine
    % (Analysis/Custom_Functions/private/speckleSeries.m). The engine paths
    % that do not depend on the written quantity (gain immunity, baseline
    % recipe vs. the documented filter, short recordings, window size and
    % cutoff validation) are protected by TestRunBloodFlow; this class
    % protects what is specific to K: the values, the identity with the flow
    % output, the missing exposure, the file name, and the error identifiers.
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
                ['TestRunSpeckleContrast_' char(java.util.UUID.randomUUID)]);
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
            info = run_SpeckleContrast('pipelineInfo');

            testCase.verifyEqual(info.version, '1.0.0');
            dataInput = info.inputs(strcmp({info.inputs.name}, 'data'));
            testCase.verifyTrue(dataInput.supportsFile);
            testCase.verifyEqual(dataInput.dataMode, 'file');

            % No ExposureMsec: K does not depend on the exposure time.
            names = {info.parameters.name};
            testCase.verifyEqual(sort(names), ...
                sort({'sType', 'KernelSize', 'bNormalize', 'BaselineCutoffHz'}));
            % PipelineManager.buildParameterDialog only renders these types.
            for k = 1:numel(info.parameters)
                testCase.verifyTrue(ismember(lower(info.parameters(k).type), ...
                    {'logical', 'numeric', 'char'}), ...
                    sprintf('Parameter "%s" has type "%s".', ...
                    info.parameters(k).name, info.parameters(k).type));
            end
            baseline = info.parameters(strcmp(names, 'BaselineCutoffHz'));
            testCase.verifyEqual(baseline.default, 1/120);

            testCase.verifyEqual(info.outputs.saveFileName, 'SpeckleContrast.dat');
        end

        function testMatchesFormula(testCase, sType, kernelSize)
            datFile = fullfile(testCase.TempFolder, 'speckle.dat');
            dat = loadData(datFile);

            out = iK(testCase, 'sType', sType, 'KernelSize', kernelSize);

            testCase.verifyClass(out, 'single');
            testCase.verifySize(out, size(dat));

            % Exact reference: explicit std / mean over each symmetric-padded
            % window (the same window for both) at sampled voxels, including
            % first/last frames and image borders.
            [ny, nx, nt] = size(dat);
            I = double(dat) ./ mean(double(dat), 3, 'omitnan');
            h = (kernelSize - 1) / 2;
            disk = fspecial('disk', h) > 0;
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
                testCase.verifyEqual(out(y, x, t), single(kExact), 'RelTol', single(1e-5), ...
                    sprintf('Voxel (%d,%d,%d)', y, x, t));
            end
        end

        function testEqualsTheSharedContrastHelper(testCase, sType)
            % The output is SPECKLECONTRAST (the K of SPECKLEMAPPING) applied
            % to the whole recording, with K <= 0 and non-finite K as NaN.
            dat = double(loadData(fullfile(testCase.TempFolder, 'speckle.dat')));
            expected = single(speckleContrast(dat, mean(dat, 3, 'omitnan'), ...
                lower(sType), 7));
            expected(~isfinite(expected) | expected <= 0) = NaN;

            out = iK(testCase, 'sType', sType, 'KernelSize', 7);

            testCase.verifyEqual(out, expected, 'RelTol', single(1e-5));
        end

        function testFlowIsTheInverseSquareOfTheKOutput(testCase, sType)
            % run_BloodFlow converts the K that run_SpeckleContrast writes:
            % flow = 1 / (T * K^2) with T the exposure time of the file.
            T = double(loadMetaData(fullfile(testCase.TempFolder, 'speckle.dat')) ...
                .exposureMsec) / 1000;
            K = iK(testCase, 'sType', sType, 'KernelSize', 5);

            flowFile = run_BloodFlow(testCase.TempFolder, 'speckle.dat', ...
                'sType', sType, 'KernelSize', 5);
            flow = loadData(flowFile);

            expected = 1 ./ (single(T) .* K.^2);
            expected(~isfinite(expected)) = NaN;
            testCase.verifyEqual(flow, expected, 'RelTol', single(1e-5));
        end

        function testWorksWithoutExposureAndRejectsTheExposureParameter(testCase)
            % K does not depend on the exposure time: a file without exposure
            % metadata works (the flow of the same file cannot be computed),
            % and the ExposureMsec parameter does not exist.
            rng(5);
            data = single(100 * (1 + 0.05 * randn(12, 14, 60)));
            writeTestDat(fullfile(testCase.TempFolder, 'noexp.dat'), data, 10);   % exposure NaN

            out = iKOf(testCase, 'noexp.dat', 'sType', 'Spatial');
            testCase.verifyTrue(all(isfinite(out(:))));

            testCase.verifyError( ...
                @() run_BloodFlow(testCase.TempFolder, 'noexp.dat'), ...
                'Umitoolbox:run_BloodFlow:MissingExposure');

            try
                run_SpeckleContrast(testCase.TempFolder, 'speckle.dat', 'ExposureMsec', 2);
                id = '';
            catch ME
                id = ME.identifier;
            end
            testCase.verifyTrue(startsWith(id, 'MATLAB:InputParser:'), ...
                'ExposureMsec must be rejected by the argument parser.');
        end

        function testWritesAHeaderedYXTFile(testCase, sType)
            datFile = fullfile(testCase.TempFolder, 'speckle.dat');

            outFile = run_SpeckleContrast(testCase.TempFolder, 'speckle.dat', ...
                'sType', sType, 'KernelSize', 7);

            testCase.verifyEqual(outFile, fullfile(testCase.TempFolder, 'SpeckleContrast.dat'));
            testCase.verifyTrue(isfile(outFile));
            testCase.verifyFalse(isfile(fullfile(testCase.TempFolder, 'SpeckleContrast_compute.dat')));
            testCase.verifyFalse(isfile(fullfile(testCase.TempFolder, 'BloodFlow.dat')), ...
                'K must not be written under the flow file name');
            outInfo = loadMetaData(outFile);
            inInfo = loadMetaData(datFile);
            testCase.verifyEqual(outInfo.dimNames, {'Y','X','T'});
            testCase.verifyEqual(outInfo.dimSizes, inInfo.dimSizes);
            testCase.verifyEqual(outInfo.dataClass, 'single');
            testCase.verifyEqual(outInfo.frameRateHz, inInfo.frameRateHz);
        end

        function testForcedMultiChunkMatchesSingleChunk(testCase, sType)
            % The memory mock forces many chunks (temporal slabs for Spatial,
            % X slabs for Temporal); the result must equal the one-chunk run.
            testCase.assumeEqual(computer, 'PCWIN64', ...
                'Chunk forcing relies on shadowing the PCWIN64 memory() built-in.');
            expected = iK(testCase, 'sType', sType, 'KernelSize', 7);
            expectedNorm = iK(testCase, 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0);
            expectedBase = iK(testCase, 'sType', sType, 'KernelSize', 7, ...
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

            actual = iK(testCase, 'sType', sType, 'KernelSize', 7);
            actualNorm = iK(testCase, 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0);
            actualBase = iK(testCase, 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0.0125);

            testCase.verifyEqual(actual, expected, 'RelTol', single(1e-4));
            testCase.verifyEqual(actualNorm, expectedNorm, 'RelTol', single(1e-4));
            testCase.verifyEqual(actualBase, expectedBase, 'RelTol', single(1e-4));
        end

        function testNormalizeWithZeroCutoffDividesByTemporalMean(testCase, sType)
            raw = iK(testCase, 'sType', sType);
            out = iK(testCase, 'sType', sType, 'bNormalize', true, 'BaselineCutoffHz', 0);

            expected = single(double(raw) ./ mean(double(raw), 3, 'omitnan'));
            testCase.verifyClass(out, 'single');
            testCase.verifyEqual(out, expected, 'RelTol', single(1e-6));

            pixelMean = mean(double(out), 3, 'omitnan');
            pixelMean = pixelMean(isfinite(pixelMean));
            testCase.verifyEqual(pixelMean, ones(size(pixelMean)), 'AbsTol', 1e-5);
        end

        function testBaselineNormalizationFollowsASlowContrastDrift(testCase, sType)
            % Synthetic recording whose speckle contrast drifts slowly: s(t)
            % from 0.04 to 0.08, so K itself drifts by a factor 2. The
            % low-passed baseline follows it, the recording mean cannot.
            rng(11);
            fs = 5;  nT = 2500;  cutoff = 1/120;
            s = reshape(linspace(0.04, 0.08, nT), 1, 1, []);
            data = single(100 * (1 + s .* randn(12, 14, nT)));
            writeTestDat(fullfile(testCase.TempFolder, 'drift.dat'), data, fs);

            nrm = iKOf(testCase, 'drift.dat', 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', cutoff);
            byMean = iKOf(testCase, 'drift.dat', 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', 0);

            rows = 4:9;  cols = 4:11;
            trace = @(a) movmean(squeeze(mean(double(a(rows, cols, :)), [1 2])), 100);
            mid = round(0.2 * nT):round(0.8 * nT);
            tBase = trace(nrm);  tMean = trace(byMean);
            testCase.verifyLessThan(max(abs(tBase(mid) - 1)), 0.1, ...
                'the low-passed baseline must follow the drift');
            testCase.verifyGreaterThan(max(abs(tMean(mid) - 1)), 0.15, ...
                'the recording mean cannot follow the drift');
        end

        function testBaselineOfKMatchesTheDocumentedRecipe(testCase, sType)
            % 1.5 Hz data with a 0.005 Hz cutoff leaves no room to decimate:
            % the output equals the documented recipe applied to K (clip at
            % 10 x median, odd reflection about the edge mean, zero-phase
            % 4th-order Butterworth) to single precision. The clip is the
            % same as for flow (one code path).
            rng(21);
            fs = 1.5;  nT = 900;  cutoff = 0.005;
            s = reshape(linspace(0.04, 0.07, nT), 1, 1, []);
            writeTestDat(fullfile(testCase.TempFolder, 'fullrate.dat'), ...
                single(100 * (1 + s .* randn(12, 14, nT))), fs);

            raw = iKOf(testCase, 'fullrate.dat', 'sType', sType, 'KernelSize', 7);
            nrm = iKOf(testCase, 'fullrate.dat', 'sType', sType, 'KernelSize', 7, ...
                'bNormalize', true, 'BaselineCutoffHz', cutoff);

            rows = 4:9;  cols = 4:11;
            Z = double(reshape(raw(rows, cols, :), [], nT)).';
            expected = Z ./ iReferenceBaseline(Z, cutoff, fs);
            actual = double(reshape(nrm(rows, cols, :), [], nT)).';
            testCase.verifyEqual(actual, expected, 'RelTol', 1e-5);
        end

        function testConstantWindowGivesNaN(testCase, sType)
            % A window with no variance (dead or saturated pixels) has K = 0:
            % NaN, as for flow. Everything else stays finite.
            rng(3);
            data = 100 + 10 * rand(12, 14, 60, 'single');
            data(1:5, 1:5, :) = 100;
            writeTestDat(fullfile(testCase.TempFolder, 'const.dat'), data, 10);

            out = iKOf(testCase, 'const.dat', 'sType', sType, 'KernelSize', 3);
            testCase.verifyTrue(all(isnan(out(2:4, 2:4, :)), 'all'));
            testCase.verifyTrue(all(isfinite(out(8:12, 8:14, :)), 'all'));
            testCase.verifyFalse(any(isinf(out), 'all'));
        end

        function testErrorIdentifiersCarryTheFunctionName(testCase)
            sv = testCase.TempFolder;

            testCase.verifyError(@() run_SpeckleContrast(sv, 'missing.dat'), ...
                'Umitoolbox:run_SpeckleContrast:FileNotFound');
            testCase.verifyError(@() run_SpeckleContrast(sv, 'speckle.tif'), ...
                'Umitoolbox:run_SpeckleContrast:UnsupportedInputFile');
            testCase.verifyError(@() run_SpeckleContrast(sv, rand(6, 5, 20, 'single')), ...
                'Umitoolbox:run_SpeckleContrast:UnsupportedInputType');

            % The fixture runs at 5 Hz: Nyquist is 2.5 Hz.
            testCase.verifyError(@() run_SpeckleContrast(sv, 'speckle.dat', ...
                'bNormalize', true, 'BaselineCutoffHz', 3), ...
                'Umitoolbox:run_SpeckleContrast:InvalidCutoff');

            % The 603-frame, 5 Hz fixture lasts 120.6 s: shorter than 1.5
            % periods of the default 120 s baseline.
            testCase.verifyWarning( ...
                @() run_SpeckleContrast(sv, 'speckle.dat', 'bNormalize', true), ...
                'Umitoolbox:run_SpeckleContrast:BaselineCutoffRaised');

            % Layouts other than Y-X-T are refused without writing anything.
            f = fullfile(sv, 'layout.dat');
            writeTestDat(f, rand(6, 5, 3, 'single'), 10, 5, 'DimNames', {'Y','X','E'});
            before = dir(sv);
            testCase.verifyError(@() run_SpeckleContrast(sv, f), ...
                'Umitoolbox:run_SpeckleContrast:unsupportedLayout');
            testCase.verifyEqual(numel(dir(sv)), numel(before), ...
                'no output may be written for a refused input');
        end
    end
end

function out = iK(testCase, varargin)
%IK Run run_SpeckleContrast on the fixture file and return its output values.
out = iKOf(testCase, 'speckle.dat', varargin{:});
end

function out = iKOf(testCase, fileName, varargin)
%IKOF Run run_SpeckleContrast on a file of the temporary folder; return its output values.
outFile = run_SpeckleContrast(testCase.TempFolder, fileName, varargin{:});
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
