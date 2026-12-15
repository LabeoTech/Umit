classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerRequiredSourceInfo < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERREQUIREDSOURCEINFO Steps that cannot work without a frame rate say so before the run.
    %
    %   A 'sourceInfo' input declared required makes preflight (and the run)
    %   raise PipelineManager's own message when the value is missing,
    %   instead of the function failing later. The first test fixes which
    %   functions need the value unconditionally; functions that read it only
    %   in some modes (numeric baseline, trial mode, baseline period, events)
    %   stay optional, because a required flag would block valid runs.
    %
    %   Data is 2 x 3 x 4 (Y, X, T): non-square.

    properties
        ProjectRoot char
        SaveFolder char
    end

    properties (Constant)
        % function -> source fields it cannot run without.
        Required = struct( ...
            'normalizeLPF', {{'frameRateHz'}}, ...
            'genAmplitudeMaps', {{'frameRateHz'}}, ...
            'HemoCorrection', {{'frameRateHz'}}, ... % required by default (no flag)
            'Ana_Speckle', {{'frameRateHz', 'exposureMsec'}})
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
            data = single(reshape(1:24, [2 3 4]));
            saveData(fullfile(testCase.SaveFolder, 'withRate.dat'), data, ...
                'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);
        end
    end

    methods (Test)
        function onlyFunctionsThatAlwaysNeedTheValueRequireIt(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            names = fieldnames(testCase.Required);
            for k = 1:numel(pm.funcList)
                name = pm.funcList(k).name;
                info = pm.funcList(k).info;
                if ~isfield(info, 'sourceInfo') || isempty(info.sourceInfo)
                    continue
                end
                requiredFields = {info.sourceInfo([info.sourceInfo.required]).sourceField};
                if ismember(name, names)
                    expected = testCase.Required.(name);
                else
                    expected = {};
                end
                testCase.verifyEqual(sort(requiredFields(:)), sort(expected(:)), ...
                    [name ': required source fields differ from the expected set.']);
            end
            for k = 1:numel(names)
                testCase.verifyTrue(any(strcmp({pm.funcList.name}, names{k})), ...
                    [names{k} ' is not in the function list.']);
            end
        end

        function missingFrameRateFailsPreflightBeforeTheRun(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            % A time series always has a frame rate in its header, so the value is
            % lost by a step: aggregating over T leaves no time axis and no rate.
            tag = pm.addStep('apply_aggregate_function', 'input', 'withRate.dat');
            pm.setParameterValue(tag, 'dimensionName', 'T');
            pm.addStep('normalizeLPF', 'input', [tag ':outData']);

            [isValid, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyFalse(isValid);
            msg = strjoin(report.errors, ' | ');
            testCase.verifySubstring(msg, 'normalizeLPF');
            testCase.verifySubstring(msg, '''FrameRateHz''');
            testCase.verifyError(@() pm.executePipeline('PrintSummary', false), ...
                'PipelineManager:validateNodePreflight:Failed');
        end

        function knownFrameRatePassesPreflight(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            pm.addStep('normalizeLPF', 'input', 'withRate.dat');

            [~, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyFalse(any(contains(report.errors, 'FrameRateHz')), ...
                strjoin(report.errors, ' | '));
        end

        function missingValueMessageDoesNotBlameTheCaller(testCase)
            try
                resolveDataInfoValue('frameRateHz', [], single(ones(2, 3, 4)), 'demoFcn');
                testCase.verifyFail('An unknown frame rate must raise an error.');
            catch ME
                testCase.verifyEqual(ME.identifier, 'Umitoolbox:demoFcn:missingFrameRateHz');
                testCase.verifySubstring(ME.message, 'earlier step');
                testCase.verifyFalse(contains(ME.message, 'injects it automatically'));
            end
        end
    end
end
