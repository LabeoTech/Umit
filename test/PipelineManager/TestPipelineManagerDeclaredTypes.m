classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerDeclaredTypes < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERDECLAREDTYPES The data types the Analysis functions declare match what they accept.
    %
    %   PipelineManager lets a step feed another only when the declared types
    %   of the output and the input intersect (or one side is the
    %   UnknownDataType wildcard). The vocabulary is
    %       Image            - .dat or array with axes Y-X (also Y-X-E)
    %       ImageTimeSeries  - .dat or array with a T axis (Y-X-T, Y-X-T-E)
    %       ProcessedData    - UMT (struct or .umt file)
    %   The first test fixes which functions take or give UMT, so a function
    %   that refuses UMT cannot declare it (the pipeline would connect and then
    %   fail at run time) and a new function must be classified on purpose. The
    %   others wire real functions: a UMT producer or a Y-X map cannot feed a
    %   step that needs image time series, and the usual chains still connect.
    %
    %   Data is 2 x 3 x 4 (Y, X, T): non-square.

    properties
        ProjectRoot char
        SaveFolder char
    end

    properties (Constant)
        % Functions with a data input that accepts a UMT (struct or .umt).
        AcceptsUmt = {'apply_aggregate_function', 'split_data_by_event', ...
            'getDataFromROI', 'calculateResponseFeatures', 'genVSM'}
        % Functions that declare a UMT among their outputs.
        ProducesUmt = {'apply_aggregate_function', 'split_data_by_event', ...
            'getDataFromROI', 'calculateResponseFeatures', 'genVSM', ...
            'genCorrelationMatrix', 'genRetinotopyMaps', 'applyRegistrationTformOnFolder'}
    end

    methods (TestClassSetup)
        function resolveProjectRoot(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
        end
    end

    methods (TestMethodSetup)
        function createSaveFolder(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.SaveFolder = fullfile(fixture.Folder, 'SaveFolder');
            mkdir(testCase.SaveFolder);
            AcqInfoStream = struct('Width', 3, 'Height', 2, 'Length', 4, ...
                'FrameRateHz', 10, 'ExposureMsec', 1);
            AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, ...
                struct('DatFile', 'green.dat', 'Length', 4, 'FrameRateHz', 10));
            save(fullfile(testCase.SaveFolder, 'AcqInfos.mat'), 'AcqInfoStream');
            saveData(fullfile(testCase.SaveFolder, 'green.dat'), ...
                single(reshape(1:24, [2 3 4])), 'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);
        end
    end

    methods (Test)
        function onlyFunctionsThatTakeOrGiveUmtDeclareIt(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            for k = 1:numel(pm.funcList)
                name = pm.funcList(k).name;
                info = pm.funcList(k).info;
                for iIn = 1:numel(info.inputs)
                    if ~(isfield(info.inputs(iIn), 'isData') && info.inputs(iIn).isData)
                        continue
                    end
                    types = cellstr(string(info.inputs(iIn).type));
                    where = sprintf('%s input "%s"', name, info.inputs(iIn).name);
                    testCase.verifyFalse(any(strcmp(types, 'UnknownDataType')), ...
                        [where ' declares the UnknownDataType wildcard.']);
                    testCase.verifyEqual(any(strcmp(types, 'ProcessedData')), ...
                        ismember(name, testCase.AcceptsUmt), ...
                        [where ': ProcessedData (UMT) must be declared exactly when the function accepts UMT.']);
                end
                declaresUmtOutput = false;
                for iOut = 1:numel(info.outputs)
                    declaresUmtOutput = declaresUmtOutput || ...
                        any(strcmp(cellstr(string(info.outputs(iOut).type)), 'ProcessedData'));
                end
                testCase.verifyEqual(declaresUmtOutput, ismember(name, testCase.ProducesUmt), ...
                    [name ': an output must declare ProcessedData (UMT) exactly when the function produces UMT.']);
            end
        end

        function aUmtProducerCannotFeedAStepThatRefusesUmt(testCase)
            testCase.verifyWiringRefused('getDataFromROI', 'GSR');
            testCase.verifyWiringRefused('getDataFromROI', 'normalizeBSLN');
            testCase.verifyWiringRefused('getDataFromROI', 'ConvertToTiff');
            testCase.verifyWiringRefused('genRetinotopyMaps', 'spatialGaussFilt');
        end

        function aStepThatNeedsUmtCannotBeFedImageData(testCase)
            testCase.verifyWiringRefused('GSR', 'calculateResponseFeatures');
            testCase.verifyWiringRefused('normalizeBSLN', 'genVSM');
        end

        function aYxMapCannotFeedAStepThatNeedsATimeAxis(testCase)
            testCase.verifyWiringRefused('SpeckleMapping', 'GSR');
            testCase.verifyWiringRefused('SpeckleMapping', 'normalizeZScore');
        end

        function theUsualChainsStillConnect(testCase)
            testCase.verifyWiringAccepted('split_data_by_event', 'normalizeBSLN');
            testCase.verifyWiringAccepted('split_data_by_event', 'genAmplitudeMaps');
            testCase.verifyWiringAccepted('GSR', 'getDataFromROI');
            testCase.verifyWiringAccepted('genRetinotopyMaps', 'genVSM');
            testCase.verifyWiringAccepted('getDataFromROI', 'calculateResponseFeatures');
            testCase.verifyWiringAccepted('apply_aggregate_function', 'ConvertToTiff');
            testCase.verifyWiringAccepted('SpeckleMapping', 'spatialGaussFilt');
        end

        function amplitudeMapsAreImagesAndFeedImageSteps(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            tagSplit = pm.addStep('split_data_by_event', 'input', 'green.dat');
            tagAmp = pm.addStep('genAmplitudeMaps', 'input', [tagSplit ':outData']);

            pm.addStep('spatialGaussFilt', 'input', [tagAmp ':outData']);
            pm.addStep('ConvertToTiff', 'input', [tagAmp ':outData']);

            try
                pm.addStep('GSR', 'input', [tagAmp ':outData']);
                testCase.verifyFail('A Y-X-E map set must not feed a step that needs a time axis.');
            catch exception
                testCase.verifySubstring(exception.message, 'Incompatible types');
            end
        end
    end

    methods (Access = private)
        function verifyWiringAccepted(testCase, sourceFcn, targetFcn)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            tag = pm.addStep(sourceFcn, 'input', 'green.dat');
            testCase.verifyNotEmpty(pm.addStep(targetFcn, 'input', [tag ':outData']), ...
                sprintf('%s -> %s should connect', sourceFcn, targetFcn));
        end

        function verifyWiringRefused(testCase, sourceFcn, targetFcn)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            tag = pm.addStep(sourceFcn, 'input', 'green.dat');
            try
                pm.addStep(targetFcn, 'input', [tag ':outData']);
                testCase.verifyFail(sprintf('%s -> %s should be refused by type', sourceFcn, targetFcn));
            catch exception
                testCase.verifySubstring(exception.message, 'Incompatible types', ...
                    sprintf('%s -> %s', sourceFcn, targetFcn));
            end
        end
    end
end
