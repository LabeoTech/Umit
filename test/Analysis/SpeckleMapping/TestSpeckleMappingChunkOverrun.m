classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestSpeckleMappingChunkOverrun < matlab.unittest.TestCase
    %TESTSPECKLEMAPPINGCHUNKOVERRUN Regression: RAM-safe chunk loops must not
    % overrun Nt/Nx when calculateMaxChunkSize's returned nChunks, combined
    % with a ceil()-rounded chunk size, needs fewer chunks than requested.
    %
    % Real system RAM cannot be controlled deterministically in a unit test,
    % so the overshoot is forced via the calculateMaxChunkSize RAM-query mock
    % (test/subFunc/calculateMaxChunkSize/mocks), following the same pattern
    % as TestHemoCompute's RAM-exhaustion/chunk-count-forcing tests.
    %
    % With TOTAL=10000, AVAILABLE=1900 against a 12x16x10 (non-square) single-precision
    % fixture, all three RAM-safe chunking calls in SpeckleMapping.m
    % overshoot (nChunks vs. ceil(N/chunkSize)); the exact counts depend on
    % the peak-memory factors of the passes (1, 20 and 24 since the contrast
    % is computed in double precision):
    %   Pass 1:            nChunks=9,   chunkT=2, actually needed=5
    %   'spatial' Pass 2:  more than Nt chunks, chunkT=1, actually needed=10
    %   'temporal' Pass 2: more than Nx chunks, chunkX=1, actually needed=16
    % Before the fix, the last loop iteration(s) read/index past the data
    % (negative frame count on the Pass-1/spatial arithmetic paths, or an
    % empty xIdx reaching spatialSlabIO's x0 = xIdx(1) on the temporal
    % path), crashing with MATLAB:badsize_mx or MATLAB:badsubscript.

    properties
        TempFolder = ''
        ProjectRoot = ''
    end

    methods (TestClassSetup)
        function configurePath(testCase)
            thisFile = which(class(testCase));
            testRoot = fileparts(thisFile);
            testCase.ProjectRoot = fileparts(fileparts(fileparts(testRoot)));
        end
    end

    methods (TestMethodSetup)
        function setup(testCase)
            testCase.assumeEqual(computer, 'PCWIN64', ...
                'Chunk-count forcing relies on shadowing the PCWIN64 memory() built-in.');

            testCase.TempFolder = fullfile(tempdir, ...
                ['TestSpeckleMappingChunkOverrun_' char(java.util.UUID.randomUUID)]);
            mkdir(testCase.TempFolder);

            Ny = 12; Nx = 16; Nt = 10; % non-square on purpose (DFR-20261109-002)

            rng(7);
            data = 0.5 + rand(Ny, Nx, Nt, 'single');

            % Headered input (.dat header Phase 5a).
            writeTestDat(fullfile(testCase.TempFolder, 'speckle.dat'), data, 5);

            AcqInfoStream = struct( ...
                'Height', Ny, ...
                'Width', Nx, ...
                'Length', Nt, ...
                'FrameRateHz', 5, ...
                'Datatype', 'single');
            save(fullfile(testCase.TempFolder, 'AcqInfos.mat'), 'AcqInfoStream');

            mocksFolder = fullfile(testCase.ProjectRoot, ...
                'test', 'subFunc', 'calculateMaxChunkSize', 'mocks');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(mocksFolder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_MODE', 'fixed'));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_TOTAL', num2str(10000, '%d')));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_AVAILABLE', num2str(1900, '%d')));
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
        function testSpatialModeDoesNotOverrunWithForcedExcessChunks(testCase)
            out = loadData(SpeckleMapping(testCase.TempFolder, 'speckle.dat', 'sType', 'spatial', 'bSaveMap', false, 'bLogScale', false));

            testCase.verifyClass(out, 'single');
            map = out;
            testCase.verifyFalse(any(isnan(map(:))), ...
                'A NaN-free synthetic fixture must not produce a NaN-populated map.');
        end

        function testTemporalModeDoesNotOverrunWithForcedExcessChunks(testCase)
            out = loadData(SpeckleMapping(testCase.TempFolder, 'speckle.dat', 'sType', 'temporal', 'bSaveMap', false, 'bLogScale', false));

            testCase.verifyClass(out, 'single');
            map = out;
            testCase.verifyFalse(any(isnan(map(:))), ...
                'A NaN-free synthetic fixture must not produce a NaN-populated map.');
        end

        function testSpatialModeMatchesStandardUnderForcedExcessChunks(testCase)
            % Not asserted bit-for-bit here: summing across many more
            % chunks than the 'temporal' path reassociates floating-point
            % addition differently than a single whole-array sum, which is
            % expected IEEE 754 noise (~1e-7 scale), not a regression. The
            % NaN-denominator fix's own bit-for-bit guarantee is covered by
            % TestSpeckleMappingNaNDenominator.m under a single chunk.
            outRAM = loadData(SpeckleMapping(testCase.TempFolder, 'speckle.dat', 'sType', 'spatial', 'bSaveMap', false, 'bLogScale', false));

            outStd = loadData(SpeckleMapping(testCase.TempFolder, iArray(testCase), 'sType', 'spatial', 'bSaveMap', false, 'bLogScale', false));

            testCase.verifyEqual(outRAM, outStd, ...
                'AbsTol', single(1e-4));
        end

        function testTemporalModeMatchesStandardUnderForcedExcessChunks(testCase)
            outRAM = loadData(SpeckleMapping(testCase.TempFolder, 'speckle.dat', 'sType', 'temporal', 'bSaveMap', false, 'bLogScale', false));

            outStd = loadData(SpeckleMapping(testCase.TempFolder, iArray(testCase), 'sType', 'temporal', 'bSaveMap', false, 'bLogScale', false));

            testCase.verifyEqual(outRAM, outStd);
        end

        function testChunkedArrayMatchesWholeArrayAlgorithm(testCase)
            % Under the forced RAM shortage an array no longer fits whole and
            % is chunked; the map must still equal the mean over time of
            % K = std / mean over the same window, computed here directly
            % with functions independent of speckleContrast.
            arr = iArray(testCase);
            I = double(arr);

            for sType = {'spatial', 'temporal'}
                if strcmp(sType{1}, 'spatial')
                    nhood = fspecial('disk', 2) > 0;
                    n = I ./ mean(I, 3, 'omitnan') - 1;
                    K = stdfilt(n, nhood) ./ (1 + imfilter(n, nhood / nnz(nhood), 'symmetric'));
                else
                    Ip = padarray(I, [0 0 2], 'symmetric');
                    K = movstd(Ip, 5, 0, 3, 'Endpoints', 'discard') ...
                        ./ movmean(Ip, 5, 3, 'Endpoints', 'discard');
                end
                expected = single(mean(K, 3, 'omitnan'));
                out = loadData(SpeckleMapping(testCase.TempFolder, arr, 'sType', sType{1}, 'bSaveMap', false, 'bLogScale', false));

                testCase.verifyEqual(out, expected, ...
                    'AbsTol', single(1e-4), ...
                    sprintf('Chunked array map differs for sType=%s.', sType{1}));
            end
        end

        function testPipelineManagerForcedChunkAllRamScenarios(testCase)
            prepareFcn = @() iPreparePMSpeckleFolder( ...
                testCase.TempFolder, testCase.ProjectRoot);
            outputs = pmCollectScenarioOutputs(prepareFcn, ...
                'SpeckleMapping', 'Input', 'speckle.dat');

            for iScenario = 1:numel(outputs)
                testCase.verifyEqual(outputs(iScenario).files, ...
                    {'speckleMap.dat'}, ...
                    sprintf('SpeckleMapping output mismatch under %s.', ...
                    outputs(iScenario).scenario));
            end
        end
    end
end

function folder = iPreparePMSpeckleFolder(sourceFolder, projectRoot)
folder = tempname(sourceFolder);
mkdir(folder);
copyfile(fullfile(sourceFolder, 'speckle.dat'), folder);
copyfile(fullfile(sourceFolder, 'AcqInfos.mat'), folder);
ensurePMReadyAcqInfos(folder, 'speckle.dat');
addpath(genpath(fullfile(projectRoot, 'test', 'Analysis', 'PMTestHelpers')));
end

function arr = iArray(testCase)
%IARRAY The fixture recording as an in-RAM Y-X-T array (Standard mode).
arr = loadData(fullfile(testCase.TempFolder, 'speckle.dat'));
end
