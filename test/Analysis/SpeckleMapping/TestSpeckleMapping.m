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

        function testArrayThatFitsInRAMIsFilteredWhole(testCase)
            % With ample RAM an array takes the single-STDFILT path: the map
            % is the plain whole-array algorithm.
            arr = iArray(testCase);
            dat = arr ./ mean(arr, 3, 'omitnan');
            kernels = struct('Spatial', single(fspecial('disk', 2) > 0), ...
                'Temporal', ones(1, 1, 5, 'single'));

            for sType = {'Spatial', 'Temporal'}
                expected = single(mean(stdfilt(dat, kernels.(sType{1})), 3, 'omitnan'));
                out = loadData(SpeckleMapping(testCase.TempFolder, arr, 'sType', sType{1}, 'bSaveMap', false, 'bLogScale', false));

                testCase.verifyEqual(out, expected, ...
                    sprintf('Whole-array map differs for sType=%s.', sType{1}));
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