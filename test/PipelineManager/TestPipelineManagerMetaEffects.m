classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerMetaEffects < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERMETAEFFECTS Optional metadata effects (addMetaEffect) and their use in preflight.
    %
    %   A function can declare what it does to the frame rate, axes and
    %   exposure of its data. Preflight follows those effects, so a step that
    %   needs a value an earlier step removed fails before the run, with a
    %   message naming that step. A function that declares nothing keeps its
    %   data's metadata unchanged (the behavior before the declaration
    %   existed).
    %
    %   Data is 2 x 3 x 4 (Y, X, T): non-square.

    properties
        ProjectRoot char
        SaveFolder char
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
            saveData(fullfile(testCase.SaveFolder, 'green.dat'), ...
                single(reshape(1:24, [2 3 4])), 'DimNames', {'Y', 'X', 'T'}, ...
                'FrameRateHz', 10, 'Info', struct('exposureMsec', 5));
        end
    end

    methods (Test)
        % -------------------------------------------------------------
        % Declaration
        % -------------------------------------------------------------
        function declarationIsStoredAndNormalized(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            info = PipelineManager.addInput(info, 'mode', 'parameter', '', ...
                'kind', 'parameter', 'default', 'T', 'callType', 'namevalue');
            info = PipelineManager.addMetaEffect(info, 'frameRateHz', 'dropped', 'when', {'mode', 'T'});
            info = PipelineManager.addMetaEffect(info, 'dimNames', 'new', ...
                'when', {'mode', 'E'}, 'map', {'YXT', 'YX'});
            info = PipelineManager.addMetaEffect(info, 'dimNames', 'new', 'value', 'YXE');
            rules = PipelineManager.metaEffects(info);
            testCase.verifyNumElements(rules, 3);
            testCase.verifyEqual(rules(3).value, {'Y', 'X', 'E'});
            testCase.verifyEqual(rules(1).when, {'mode', 'T'});
        end

        function invalidDeclarationsAreRejected(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            id = 'Umitoolbox:PipelineManager:invalidMetaEffect';
            add = @(varargin) PipelineManager.addMetaEffect(info, varargin{:});
            testCase.verifyError(@() add('gain', 'dropped'), id);
            testCase.verifyError(@() add('frameRateHz', 'removed'), id);
            testCase.verifyError(@() add('frameRateHz', 'dropped', 'value', 1), id);
            testCase.verifyError(@() add('frameRateHz', 'new'), id);
            testCase.verifyError(@() add('frameRateHz', 'new', 'value', 1, 'fromParameter', 'p'), id);
            testCase.verifyError(@() add('frameRateHz', 'new', 'value', -3), id);
            testCase.verifyError(@() add('frameRateHz', 'new', 'map', {'YXT', 'YX'}), id);
            testCase.verifyError(@() add('dimNames', 'new', 'value', 'XYT'), id);
            testCase.verifyError(@() add('dimNames', 'new', 'map', {'YXT'}), id);
            testCase.verifyError(@() add('dimNames', 'new', 'map', {'YXT', 'TXY'}), id);
            testCase.verifyError(@() add('frameRateHz', 'dropped', 'when', 'T'), id);
            testCase.verifyError(@() add('frameRateHz', 'dropped', 'color', 1), id);
            testCase.verifyError(@() add('frameRateHz', 'new', 'fromParameter', ''), id);
        end

        function aFallbackRuleMustBeLast(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            info = PipelineManager.addMetaEffect(info, 'frameRateHz', 'dropped');
            testCase.verifyError(@() PipelineManager.addMetaEffect(info, 'frameRateHz', ...
                'new', 'value', 5, 'when', {'p', 1}), 'Umitoolbox:PipelineManager:invalidMetaEffect');
        end

        function rulesMustNameDeclaredParameters(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            info = PipelineManager.addMetaEffect(info, 'frameRateHz', 'dropped', 'when', {'ghost', 1});
            testCase.verifyError(@() PipelineManager.validateMetaEffects(info, 'demo'), ...
                'Umitoolbox:PipelineManager:invalidMetaEffect');
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            info = PipelineManager.addMetaEffect(info, 'frameRateHz', 'new', 'fromParameter', 'ghost');
            testCase.verifyError(@() PipelineManager.validateMetaEffects(info, 'demo'), ...
                'Umitoolbox:PipelineManager:invalidMetaEffect');
        end

        function plainFunctionsCarryNoRules(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            testCase.verifyFalse(isfield(info, 'metaEffects'));
            testCase.verifyEmpty(PipelineManager.metaEffects(info));
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            declared = {'apply_aggregate_function', 'split_data_by_event', ...
                'genAmplitudeMaps', 'SpeckleMapping'};
            for k = 1:numel(pm.funcList)
                name = pm.funcList(k).name;
                if ~ismember(name, declared)
                    testCase.verifyEmpty(PipelineManager.metaEffects(pm.funcList(k).info), ...
                        [name ' declares metadata effects unexpectedly.']);
                end
            end
        end

        % -------------------------------------------------------------
        % Prediction
        % -------------------------------------------------------------
        function predictionFollowsTheRules(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            info = PipelineManager.addMetaEffect(info, 'frameRateHz', 'dropped', 'when', {'mode', 'T'});
            info = PipelineManager.addMetaEffect(info, 'frameRateHz', 'new', 'fromParameter', 'rate');
            info = PipelineManager.addMetaEffect(info, 'dimNames', 'new', 'when', {'mode', 'T'}, ...
                'map', {'YXT', 'YX'; 'YXTE', 'YXE'});
            info = PipelineManager.addMetaEffect(info, 'exposureMsec', 'new', 'value', 2);
            rules = PipelineManager.metaEffects(info);
            in = struct('frameRateHz', 10, 'exposureMsec', 5, 'dimNames', {{'Y', 'X', 'T', 'E'}});

            [out, unresolved] = PipelineManager.applyMetaEffects(rules, in, struct('mode', 'T', 'rate', 7));
            testCase.verifyTrue(isnan(out.frameRateHz));
            testCase.verifyEqual(out.dimNames, {'Y', 'X', 'E'});
            testCase.verifyEqual(out.exposureMsec, 2);
            testCase.verifyEqual(fieldnames(unresolved), {'frameRateHz'});
            testCase.verifyEqual(unresolved.frameRateHz.effect, 'dropped');

            [out, unresolved] = PipelineManager.applyMetaEffects(rules, in, struct('mode', 'E', 'rate', 7));
            testCase.verifyEqual(out.frameRateHz, 7, 'the fallback rule takes the parameter value');
            testCase.verifyEqual(out.dimNames, {'Y', 'X', 'T', 'E'}, 'no rule applies: unchanged');
            testCase.verifyEmpty(fieldnames(unresolved));
        end

        function anUnlistedLayoutOrMissingParameterGivesUnknown(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            info = PipelineManager.addMetaEffect(info, 'dimNames', 'new', 'map', {'YXT', 'YX'});
            info = PipelineManager.addMetaEffect(info, 'frameRateHz', 'new', 'fromParameter', 'rate');
            rules = PipelineManager.metaEffects(info);
            in = struct('frameRateHz', 10, 'exposureMsec', NaN, 'dimNames', {{'Y', 'X', 'E'}});
            [out, unresolved] = PipelineManager.applyMetaEffects(rules, in, struct());
            testCase.verifyEmpty(out, 'nothing is known afterwards (the exposure was unknown too)');
            testCase.verifyEqual(sort(fieldnames(unresolved)), {'dimNames'; 'frameRateHz'});

            out = PipelineManager.applyMetaEffects(rules, [], struct('rate', 4));
            testCase.verifyEqual(out.frameRateHz, 4, 'a value can be set when nothing was known');
            out = PipelineManager.applyMetaEffects(PipelineManager.emptyMetaEffects(), [], struct());
            testCase.verifyEmpty(out);
        end

        % -------------------------------------------------------------
        % Preflight with real functions
        % -------------------------------------------------------------
        function aTimeAggregatedBranchFailsPreflightBeforeTheRun(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('apply_aggregate_function', 'input', 'green.dat');
            pm.setParameterValue(tag, 'dimensionName', 'T');
            pm.addStep('normalizeLPF', 'input', [tag ':outData']);

            [isValid, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyFalse(isValid);
            msg = strjoin(report.errors, ' | ');
            testCase.verifySubstring(msg, 'normalizeLPF');
            testCase.verifySubstring(msg, 'removed by step');
            testCase.verifySubstring(msg, 'apply_aggregate_function');
            testCase.verifySubstring(msg, 'dimensionName = T');
        end

        function anEventAggregatedBranchPassesPreflight(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('apply_aggregate_function', 'input', 'green.dat');
            pm.setParameterValue(tag, 'dimensionName', 'E');
            pm.addStep('normalizeLPF', 'input', [tag ':outData']);

            [~, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyFalse(any(contains(report.errors, 'frame rate')), ...
                strjoin(report.errors, ' | '));
        end

        function aStepWithoutRulesLeavesTheMetadataUnchanged(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('GSR', 'input', 'green.dat');
            pm.addStep('normalizeLPF', 'input', [tag ':outData']);
            [~, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyFalse(any(contains(report.errors, 'frame rate')), ...
                strjoin(report.errors, ' | '));
        end

        % -------------------------------------------------------------
        % The declared rules agree with what the functions really write
        % -------------------------------------------------------------
        function declaredRulesMatchTheHeadersTheFunctionsWrite(testCase)
            folder = fullfile(testCase.SaveFolder, 'events');
            mkdir(folder);
            source = fullfile(testCase.ProjectRoot, 'test', 'Analysis', 'TestingData_with_events');
            testCase.assumeTrue(isfolder(source), 'The event fixture folder is missing.');
            for name = {'AcqInfos.mat', 'events.mat', 'green.dat'}
                copyfile(fullfile(source, name{1}), fullfile(folder, name{1}));
            end
            green = fullfile(folder, 'green.dat');

            % Y-X-T -> Y-X-T-E
            split = split_data_by_event(green, folder);
            testCase.verifyPredictionMatches('split_data_by_event', struct(), green, split);

            % T aggregation: Y-X-T -> Y-X (no frame rate), Y-X-T-E -> Y-X-E
            outT = apply_aggregate_function(green, folder, 'dimensionName', 'T');
            testCase.verifyPredictionMatches('apply_aggregate_function', ...
                struct('dimensionName', 'T'), green, outT);
            outT = apply_aggregate_function(split, folder, 'dimensionName', 'T');
            testCase.verifyPredictionMatches('apply_aggregate_function', ...
                struct('dimensionName', 'T'), split, outT);

            % E aggregation: Y-X-T -> Y-X-T-E, Y-X-T-E stays Y-X-T-E
            outE = apply_aggregate_function(green, folder, 'dimensionName', 'E');
            testCase.verifyPredictionMatches('apply_aggregate_function', ...
                struct('dimensionName', 'E'), green, outE);
            outE = apply_aggregate_function(split, folder, 'dimensionName', 'E');
            testCase.verifyPredictionMatches('apply_aggregate_function', ...
                struct('dimensionName', 'E'), split, outE);

            % Y-X-T-E -> Y-X-E map without a frame rate
            maps = genAmplitudeMaps(split, folder);
            testCase.verifyPredictionMatches('genAmplitudeMaps', struct(), split, maps);
        end

        function speckleMapRuleMatchesTheHeaderItWrites(testCase)
            source = fullfile(testCase.ProjectRoot, 'test', 'Analysis', 'TestingData_speckle');
            testCase.assumeTrue(isfolder(source), 'The speckle fixture folder is missing.');
            folder = fullfile(testCase.SaveFolder, 'speckle');
            mkdir(folder);
            copyfile(fullfile(source, 'speckle.dat'), fullfile(folder, 'speckle.dat'));
            copyfile(fullfile(source, 'AcqInfos.mat'), fullfile(folder, 'AcqInfos.mat'));
            out = SpeckleMapping(folder, 'speckle.dat', 'sType', 'Temporal', ...
                'bSaveMap', false, 'bLogScale', false);
            testCase.verifyPredictionMatches('SpeckleMapping', struct(), ...
                fullfile(folder, 'speckle.dat'), out);
        end

        function theMessageTellsWhichStepRemovedTheValue(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('apply_aggregate_function', 'input', 'green.dat');
            pm.setParameterValue(tag, 'dimensionName', 'T');
            pm.addStep('normalizeLPF', 'input', [tag ':outData']);
            [~, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyTrue(any(contains(report.errors, 'It was removed by step 1')), ...
                strjoin(report.errors, ' | '));
        end
    end

    methods (Access = private)
        function verifyPredictionMatches(testCase, fcnName, params, inFile, outFile)
            %VERIFYPREDICTIONMATCHES The predicted metadata equals the header of the written file.
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            rules = PipelineManager.metaEffects( ...
                pm.funcList(strcmp({pm.funcList.name}, fcnName)).info);
            testCase.assertNotEmpty(rules, [fcnName ' declares no rules.']);
            inHeader = loadMetaData(inFile);
            inInfo = struct('frameRateHz', inHeader.frameRateHz, ...
                'exposureMsec', inHeader.exposureMsec, ...
                'dimNames', {cellstr(string(inHeader.dimNames(:).'))});
            predicted = PipelineManager.applyMetaEffects(rules, inInfo, params);
            if isempty(predicted)
                predicted = struct('frameRateHz', NaN, 'exposureMsec', NaN, 'dimNames', {{}});
            end
            actual = loadMetaData(outFile);
            where = sprintf('%s %s on %s', fcnName, jsonencode(params), ...
                strjoin(cellstr(string(inHeader.dimNames)), '-'));
            testCase.verifyEqual(cellstr(string(actual.dimNames(:).')), predicted.dimNames, ...
                [where ': axes']);
            testCase.verifyEqual(actual.frameRateHz, predicted.frameRateHz, [where ': frame rate']);
            testCase.verifyEqual(actual.exposureMsec, predicted.exposureMsec, [where ': exposure']);
        end
    end
end
