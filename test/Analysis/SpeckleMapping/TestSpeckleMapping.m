classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestSpeckleMapping < matlab.unittest.TestCase
    %TESTSPECKLEMAPPING Unit tests for SpeckleMapping.
    %
    % Uses the real fixture folder:
    %   Analysis/TestingData_speckle

    properties
        FixtureFolder = ''
        TempFolder = ''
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
                ['TestSpeckleMapping_' char(java.util.UUID.randomUUID)]);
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
        function testStandardTemporalWritesDat(testCase)
            out = SpeckleMapping(testCase.TempFolder, iArray(testCase), 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', false);

            testCase.verifyEqual(out, fullfile(testCase.TempFolder, 'speckleMap.dat'));
            testCase.verifyTrue(isfile(out));
            info = loadMetaData(out);
            testCase.verifyEqual(info.format, 'header');
            testCase.verifyEqual(cellstr(string(info.dimNames)), {'Y','X'});
            testCase.verifyEqual(char(string(info.dataClass)), 'single');
            testCase.verifyClass(loadData(out), 'single');
        end

        function testStandardSpatialWritesDat(testCase)
            out = SpeckleMapping(testCase.TempFolder, iArray(testCase), 'sType', 'Spatial', 'bSaveMap', false, 'bLogScale', false);

            info = loadMetaData(out);
            testCase.verifyEqual(cellstr(string(info.dimNames)), {'Y','X'});
            testCase.verifyClass(loadData(out), 'single');
        end

        function testLowRAMTemporalWritesDat(testCase)
            out = SpeckleMapping(testCase.TempFolder, 'speckle.dat', 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', false);

            testCase.verifyEqual(out, fullfile(testCase.TempFolder, 'speckleMap.dat'));
            info = loadMetaData(out);
            testCase.verifyEqual(cellstr(string(info.dimNames)), {'Y','X'});
            testCase.verifyClass(loadData(out), 'single');
        end

        function testLogScaleOption(testCase)
            outNoLog = loadData(SpeckleMapping(testCase.TempFolder, iArray(testCase), 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', false));

            outLog = loadData(SpeckleMapping(testCase.TempFolder, iArray(testCase), 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', true));

            a = outNoLog;
            b = outLog;

            testCase.verifySize(a, size(b));
            testCase.verifyFalse(isequaln(a, b));
        end

        function testSaveMapWritesTiff(testCase)
            tifFile = fullfile(testCase.TempFolder, 'std_speckle.tiff');
            if isfile(tifFile)
                delete(tifFile);
            end

            SpeckleMapping(testCase.TempFolder, iArray(testCase), 'sType', 'Temporal', 'bSaveMap', true, 'bLogScale', false);

            testCase.verifyTrue(isfile(tifFile));
        end

        function testInvalidSTypeErrors(testCase)
            testCase.verifyError( ...
                @() SpeckleMapping(testCase.TempFolder, 'speckle.dat', 'sType', 'InvalidMode', 'bSaveMap', false, 'bLogScale', false), ...
                'Umitoolbox:SpeckleMapping:InvalidSType');
        end

        function testMissingFileErrors(testCase)
            delete(fullfile(testCase.TempFolder, 'speckle.dat'));

            testCase.verifyError( ...
                @() SpeckleMapping(testCase.TempFolder, 'speckle.dat', 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', false), ...
                'Umitoolbox:SpeckleMapping:FileNotFound');
        end

        function testFilenameSelectsLowRAMAndArraySelectsStandard(testCase)
            % The type of "data" is the only mode switch: a filename and the
            % same data as an array give the same map.
            for sType = {'Spatial', 'Temporal'}
                fromFile = loadData(SpeckleMapping(testCase.TempFolder, 'speckle.dat', ...
                    'sType', sType{1}, 'bSaveMap', false, 'bLogScale', true));
                fromArray = loadData(SpeckleMapping(testCase.TempFolder, iArray(testCase), ...
                    'sType', sType{1}, 'bSaveMap', false, 'bLogScale', true));

                testCase.verifyEqual(fromArray, ...
                    fromFile, 'AbsTol', single(1e-5), ...
                    sprintf('Array and file maps differ for sType=%s.', sType{1}));
            end
        end

        function testArrayThatFitsInRAMIsTheMeanWindowContrast(testCase)
            % With ample RAM an array takes the whole-array path: the map is
            % the mean over time of K = std / mean over the same window,
            % checked against an independent implementation (STDFILT /
            % MOVSTD and MOVMEAN).
            arr = iArray(testCase);

            for sType = {'Spatial', 'Temporal'}
                expected = iReferenceMap(arr, sType{1});
                out = loadData(SpeckleMapping(testCase.TempFolder, arr, 'sType', sType{1}, 'bSaveMap', false, 'bLogScale', false));

                testCase.verifyEqual(out, expected, 'RelTol', single(1e-5), ...
                    sprintf('Whole-array map differs for sType=%s.', sType{1}));
            end
        end

        function testMapMatchesTheContrastOfRunBloodFlow(testCase)
            % SpeckleMapping and run_BloodFlow share one K: the map is the
            % mean over time of the K behind run_BloodFlow's flow
            % (flow = 1 / (T K^2)) for the same window (5).
            T = double(loadMetaData(fullfile(testCase.TempFolder, 'speckle.dat')) ...
                .exposureMsec) / 1000;

            for sType = {'Spatial', 'Temporal'}
                map = loadData(SpeckleMapping(testCase.TempFolder, 'speckle.dat', ...
                    'sType', sType{1}, 'bSaveMap', false, 'bLogScale', false));
                flow = loadData(run_BloodFlow(testCase.TempFolder, 'speckle.dat', ...
                    'sType', sType{1}, 'KernelSize', 5));
                K = 1 ./ sqrt(T * double(flow));

                testCase.verifyEqual(map, single(mean(K, 3, 'omitnan')), ...
                    'RelTol', single(1e-4), ...
                    sprintf('Map and flow contrast differ for sType=%s.', sType{1}));
            end
        end


        function testDoubleArrayMatchesSingleArray(testCase)
            % Array input is converted to single chunk by chunk.
            arr = iArray(testCase);

            fromSingle = loadData(SpeckleMapping(testCase.TempFolder, arr, 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', false));

            fromDouble = loadData(SpeckleMapping(testCase.TempFolder, double(arr), 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', false));

            testCase.verifyEqual(fromDouble, ...
                fromSingle);
        end

        function testRejectsUnsupportedArrays(testCase)
            testCase.verifyError( ...
                @() SpeckleMapping(testCase.TempFolder, zeros(4, 4, 'single'), 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', false), ...
                'Umitoolbox:SpeckleMapping:unsupportedLayout');
            testCase.verifyError( ...
                @() SpeckleMapping(testCase.TempFolder, {1}, 'sType', 'Temporal', 'bSaveMap', false, 'bLogScale', false), ...
                'Umitoolbox:SpeckleMapping:UnsupportedInputType');
        end
    end
end

function arr = iArray(testCase)
%IARRAY The fixture recording as an in-RAM Y-X-T array.
arr = loadData(fullfile(testCase.TempFolder, 'speckle.dat'));
end

function map = iReferenceMap(arr, sType)
%IREFERENCEMAP Mean over time of K = std / mean over the same window.
%   Window: a disk of diameter 5 (Spatial; the intensity is first divided by
%   its recording mean) or 5 consecutive frames (Temporal), from MATLAB
%   functions independent of speckleContrast.
I = double(arr);
if strcmpi(sType, 'Spatial')
    nhood = fspecial('disk', 2) > 0;
    n = I ./ mean(I, 3, 'omitnan') - 1;
    K = stdfilt(n, nhood) ./ (1 + imfilter(n, nhood / nnz(nhood), 'symmetric'));
else
    Ip = padarray(I, [0 0 2], 'symmetric');
    K = movstd(Ip, 5, 0, 3, 'Endpoints', 'discard') ...
        ./ movmean(Ip, 5, 3, 'Endpoints', 'discard');
end
map = single(mean(K, 3, 'omitnan'));
end