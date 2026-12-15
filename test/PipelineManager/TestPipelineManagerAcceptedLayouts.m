classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerAcceptedLayouts < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERACCEPTEDLAYOUTS Optional accepted layouts (addAcceptedLayouts) and their use in preflight.
    %
    %   A function that refuses some .dat layouts (it calls assertDatLayout)
    %   can declare the layouts it accepts for a data input. Preflight then
    %   reports a step whose input will have other axes before the run, with
    %   the step that produced those axes. A function that declares nothing is
    %   not checked, and unknown axes (UMT path, run-time metaData) never block.
    %
    %   Data is 2 x 3 x 4: Y, X, T (or E, F) with distinct sizes.

    properties
        ProjectRoot char
        SaveFolder char
    end

    properties (Constant)
        % Functions that declare accepted layouts. run_BloodFlow and
        % run_SpeckleContrast share private/speckleSeries.m.
        Declared = {'apply_aggregate_function', 'genAmplitudeMaps', 'Ana_Speckle', 'ConvertToTiff', ...
            'GSR', 'HemoCompute', 'HemoCorrection', 'normalizeBSLN', 'normalizeLPF', 'normalizeZScore', ...
            'apply_detrend', 'SpeckleMapping', 'split_data_by_event', 'genRetinotopyMaps', ...
            'genCorrelationMatrix', 'getDataFromROI', 'run_BloodFlow', 'run_SpeckleContrast'}
        % Source files that call assertDatLayout but declare nothing on purpose.
        NotDeclared = {'createRegistrationTform'}  % no data input: it reads a reference source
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
            saveData(fullfile(testCase.SaveFolder, 'green.dat'), data, ...
                'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);
            saveData(fullfile(testCase.SaveFolder, 'maps.dat'), data, 'DimNames', {'Y', 'X', 'E'});
            saveData(fullfile(testCase.SaveFolder, 'frames.dat'), data, 'DimNames', {'Y', 'X', 'F'});
        end
    end

    methods (Test)
        % -------------------------------------------------------------
        % Declaration
        % -------------------------------------------------------------
        function declarationIsStored(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            testCase.verifyFalse(isfield(info, 'metaEffects') || isfield(info, 'acceptedLayouts'));
            info = PipelineManager.addAcceptedLayouts(info, 'data', {'YXT', 'YXTE'});
            info = PipelineManager.addAcceptedLayouts(info, 'ref', "YXT");
            decls = PipelineManager.acceptedLayouts(info);
            testCase.verifyEqual({decls.input}, {'data', 'ref'});
            testCase.verifyEqual(decls(1).layouts, {'YXT', 'YXTE'});
            testCase.verifyEmpty(PipelineManager.acceptedLayouts( ...
                PipelineManager.createPipelineInfo('demo', 'demo')));
        end

        function invalidDeclarationsAreRejected(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            id = 'Umitoolbox:PipelineManager:invalidAcceptedLayouts';
            add = @(varargin) PipelineManager.addAcceptedLayouts(info, varargin{:});
            testCase.verifyError(@() add('', {'YXT'}), id);
            testCase.verifyError(@() add('data', {}), id);
            testCase.verifyError(@() add('data', 5), id);
            testCase.verifyError(@() add('data', {'XYT'}), id);
            testCase.verifyError(@() add('data', {'YXTT'}), id);
            testCase.verifyError(@() add('data', {'YXET'}), id);
            testCase.verifyError(@() add('data', {'YXT', 'YXT'}), id);
            once = add('data', {'YXT'});
            testCase.verifyError(@() PipelineManager.addAcceptedLayouts(once, 'data', {'YXTE'}), id);
        end

        function theInputMustBeADeclaredDataInput(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'demo');
            info = PipelineManager.addAcceptedLayouts(info, 'ghost', {'YXT'});
            testCase.verifyError(@() PipelineManager.validateAcceptedLayouts(info, 'demo'), ...
                'Umitoolbox:PipelineManager:invalidAcceptedLayouts');
        end

        function undeclaredFunctionsCarryNothing(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            for k = 1:numel(pm.funcList)
                name = pm.funcList(k).name;
                if ~ismember(name, testCase.Declared)
                    testCase.verifyEmpty(PipelineManager.acceptedLayouts(pm.funcList(k).info), ...
                        [name ' declares accepted layouts unexpectedly.']);
                end
            end
        end

        % -------------------------------------------------------------
        % Preflight with real functions
        % -------------------------------------------------------------
        function aTimeAggregatedBranchIsRefusedWithItsOrigin(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('apply_aggregate_function', 'input', 'green.dat');
            pm.setParameterValue(tag, 'dimensionName', 'T');
            pm.addStep('normalizeLPF', 'input', [tag ':outData']);

            [isValid, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyFalse(isValid);
            msg = testCase.layoutMessage(report);
            testCase.verifyTrue(~isempty(regexp(msg, 'Step \d+ \(normalizeLPF\)', 'once')), msg);
            testCase.verifySubstring(msg, 'input "data" will have axes Y-X,');
            testCase.verifySubstring(msg, 'accepts only Y-X-T or Y-X-T-E');
            testCase.verifySubstring(msg, ...
                'The axes come from step 1 (apply_aggregate_function, dimensionName = T).');
        end

        function aFileSourceWithRefusedAxesNamesTheFile(testCase)
            % A Y-X-T-E file is a time series (the type fits), but genRetinotopyMaps
            % accepts only Y-X-T: preflight reports the layout.
            saveData(fullfile(testCase.SaveFolder, 'trials.dat'), single(reshape(1:24, [2 3 2 2])), ...
                'DimNames', {'Y', 'X', 'T', 'E'}, 'FrameRateHz', 10);
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            pm.addStep('genRetinotopyMaps', 'input', 'trials.dat');
            [~, report] = pm.validateNodePreflight('throwOnError', false);
            msg = testCase.layoutMessage(report);
            testCase.verifySubstring(msg, 'will have axes Y-X-T-E');
            testCase.verifySubstring(msg, 'accepts only Y-X-T.');
            testCase.verifySubstring(msg, 'trials.dat');
        end

        function acceptedAxesRaiseNothing(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('GSR', 'input', 'green.dat');
            pm.addStep('normalizeLPF', 'input', [tag ':outData']);
            [~, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyEmpty(testCase.layoutMessage(report), strjoin(report.errors, ' | '));
        end

        function anEventSplitStepFeedsAnEventSplitConsumer(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('split_data_by_event', 'input', 'green.dat');
            pm.addStep('genAmplitudeMaps', 'input', [tag ':outData']);
            [~, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyEmpty(testCase.layoutMessage(report), strjoin(report.errors, ' | '));

            % genAmplitudeMaps needs Y-X-T-E: the continuous recording is refused.
            pm2 = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            pm2.addStep('genAmplitudeMaps', 'input', 'green.dat');
            [~, report2] = pm2.validateNodePreflight('throwOnError', false);
            testCase.verifySubstring(testCase.layoutMessage(report2), 'accepts only Y-X-T-E');
        end

        function aUmtPathLeavesTheAxesUnknown(testCase)
            % frames.dat (Y-X-F) is read by getDataFromROI, which gives UMT
            % data: apply_aggregate_function then gets a UMT, not Y-X-F.
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            tag = pm.addStep('getDataFromROI', 'input', 'frames.dat');
            pm.addStep('apply_aggregate_function', 'input', [tag ':outData']);
            [~, report] = pm.validateNodePreflight('throwOnError', false);
            testCase.verifyEmpty(testCase.layoutMessage(report), strjoin(report.errors, ' | '));

            % The same file read directly by apply_aggregate_function is refused.
            pm2 = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            pm2.addStep('apply_aggregate_function', 'input', 'frames.dat');
            [~, report2] = pm2.validateNodePreflight('throwOnError', false);
            testCase.verifySubstring(testCase.layoutMessage(report2), 'will have axes Y-X-F');
        end

        function aRefusedFolderFailsForItselfOnly(testCase)
            second = fullfile(fileparts(testCase.SaveFolder), 'SaveFolder2');
            mkdir(second);
            data = single(reshape(1:24, [2 3 4]));
            saveData(fullfile(second, 'green.dat'), data, 'DimNames', {'Y', 'X', 'E'});
            saveData(fullfile(second, 'maps.dat'), data, 'DimNames', {'Y', 'X', 'E'});
            saveData(fullfile(second, 'frames.dat'), data, 'DimNames', {'Y', 'X', 'F'});

            pm = PipelineManager({testCase.SaveFolder, second}, {'Missing', 'Missing'}, testCase.ProjectRoot);
            pm.addStep('normalizeLPF', 'input', 'green.dat');
            [~, report] = pm.validateNodePreflight('throwOnError', false);
            layoutErrors = report.folderErrors(contains({report.folderErrors.message}, 'accepts only'));
            testCase.verifyNumElements(layoutErrors, 1);
            testCase.verifyEqual(layoutErrors.saveFolder, second);
        end

        % -------------------------------------------------------------
        % The declarations agree with the functions' own checks
        % -------------------------------------------------------------
        function declaredLayoutsEqualTheListsTheFunctionsCheck(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            for k = 1:numel(pm.funcList)
                name = pm.funcList(k).name;
                if ~ismember(name, testCase.Declared)
                    continue
                end
                declared = PipelineManager.acceptedLayouts(pm.funcList(k).info);
                testCase.assertNotEmpty(declared, [name ' should declare accepted layouts.']);
                candidates = testCase.layoutListsInSource(pm.funcList(k));
                testCase.assertNotEmpty(candidates, [name ': no layout list found in its source.']);
                for iDecl = 1:numel(declared)
                    isListed = any(cellfun(@(c) isequal(sort(c), sort(declared(iDecl).layouts)), candidates));
                    testCase.verifyTrue(isListed, sprintf( ...
                        '%s: declared layouts {%s} match no assertDatLayout list in its source.', ...
                        name, strjoin(declared(iDecl).layouts, ',')));
                end
            end
        end

        function everyFunctionThatChecksLayoutsIsDeclaredOrListed(testCase)
            % A new function that calls assertDatLayout must be declared on
            % purpose or named in NotDeclared.
            analysis = fullfile(testCase.ProjectRoot, 'Analysis');
            files = dir(fullfile(analysis, '**', '*.m'));
            known = [testCase.Declared, testCase.NotDeclared, {'speckleSeries', 'funcTemplate'}];
            for k = 1:numel(files)
                [~, base] = fileparts(files(k).name);
                text = fileread(fullfile(files(k).folder, files(k).name));
                if contains(text, 'assertDatLayout(') && ~ismember(base, known)
                    testCase.verifyFail(sprintf(['%s calls assertDatLayout but declares no accepted ' ...
                        'layouts and is not in NotDeclared.'], base));
                end
            end
        end
    end

    methods (Access = private)
        function msg = layoutMessage(~, report)
            %LAYOUTMESSAGE The preflight errors that are about accepted layouts, joined.
            hits = report.errors(contains(report.errors, 'accepts only'));
            msg = strjoin(hits, ' | ');
        end

        function candidates = layoutListsInSource(~, entry)
            %LAYOUTLISTSINSOURCE Layout lists written as {{'Y','X','T'}, ...} in the function's source.
            file = fullfile(entry.folder, [entry.name '.m']);
            if any(strcmp(entry.name, {'run_BloodFlow', 'run_SpeckleContrast'}))
                file = fullfile(entry.folder, 'private', 'speckleSeries.m');
            end
            text = fileread(file);
            lists = regexp(text, '\{\s*(?:\{[^{}]*\}\s*,?\s*)+\}', 'match');
            candidates = {};
            for k = 1:numel(lists)
                inner = regexp(lists{k}, '\{([^{}]*)\}', 'tokens');
                layouts = cell(1, numel(inner));
                for j = 1:numel(inner)
                    letters = regexp(inner{j}{1}, '''(\w+)''', 'tokens');
                    layouts{j} = strjoin(cellfun(@(c) c{1}, letters, 'UniformOutput', false), '');
                end
                if all(~cellfun(@isempty, layouts)) && all(startsWith(layouts, 'YX'))
                    candidates{end+1} = layouts; %#ok<AGROW>
                end
            end
        end
    end
end
