classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerRamFactor < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERRAMFACTOR Per-function peak-RAM factor (pipelineInfo ramFactor).
    %
    %   A function may declare, through PipelineManager.createPipelineInfo(...,
    %   'ramFactor', F), the peak RAM it needs when its DATA input is delivered
    %   as an in-RAM array, as a multiple of the input file size. In Auto mode
    %   PipelineManager loads the input into RAM when
    %
    %       available >= F * fileBytes + ramSafetyOverheadPct * available
    %
    %   with F the declared factor, or ramSafetyDataMultiplier when the function
    %   declares none. In the lookahead branch F is the largest factor among the
    %   destination step and the RAM-needing steps of the lookahead window.
    %
    %   Available RAM is injected through the memory() shadow of
    %   test/subFunc/calculateMaxChunkSize/mocks, so decisions are exact and
    %   machine independent. The fixtures pmRamPlain (no declaration),
    %   pmRamDeclared (ramFactor 5) and pmRamNeedsRam (RAM-only input,
    %   ramFactor 6) all add 1 to the data.

    properties
        ProjectRoot char
        SaveFolder char
        SourceFile char
        FileBytes double
    end

    properties (Constant)
        DefaultFactor = 2.0        % ramSafetyDataMultiplier
        OverheadPct = 0.15         % ramSafetyOverheadPct
    end

    methods (TestClassSetup)
        function resolveProjectRoot(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
        end
    end

    methods (TestMethodSetup)
        function createFixtures(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.SaveFolder = fullfile(fixture.Folder, 'SaveFolder');
            mkdir(testCase.SaveFolder);

            AcqInfoStream = struct('Width', 3, 'Height', 2, 'Length', 4, ...
                'FrameRateHz', 10, 'ExposureMsec', 1);
            AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, ...
                struct('DatFile', 'green.dat', 'Length', 4, 'FrameRateHz', 10));
            save(fullfile(testCase.SaveFolder, 'AcqInfos.mat'), 'AcqInfoStream');
            testCase.SourceFile = fullfile(testCase.SaveFolder, 'green.dat');
            saveData(testCase.SourceFile, single(reshape(1:24, [2 3 4])), ...
                'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);
            testCase.FileBytes = double(dir(testCase.SourceFile).bytes);

            parserFolder = iCreateFixtureCategory(testCase.ProjectRoot);
            testCase.addTeardown(@() iRemoveFixtureCategory(parserFolder, testCase.ProjectRoot));
        end
    end

    methods (Test)
        % ------------------------------------------------ contract
        function aFunctionDeclaresNoFactorByDefault(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.');
            testCase.verifyTrue(isfield(info, 'ramFactor'));
            testCase.verifyEmpty(info.ramFactor);
        end

        function theFactorIsStoredAsADouble(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.', ...
                'ramFactor', single(2.5));
            testCase.verifyEqual(info.ramFactor, 2.5);
            testCase.verifyClass(info.ramFactor, 'double');

            info = PipelineManager.createPipelineInfo('demo', 'Demo function.', ...
                'ramFactor', int8(3));
            testCase.verifyEqual(info.ramFactor, 3);
        end

        function aFactorOfEmptyMeansNotDeclared(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.', 'ramFactor', []);
            testCase.verifyEmpty(info.ramFactor);
        end

        function anInvalidFactorIsRefused(testCase)
            id = 'Umitoolbox:PipelineManager:invalidRamFactor';
            bad = {0, -1, NaN, Inf, -Inf, [1 2], '3', "3", true, 1 + 2i, {3}, struct('a', 1)};
            for k = 1:numel(bad)
                testCase.verifyError(@() PipelineManager.createPipelineInfo( ...
                    'demo', 'Demo function.', 'ramFactor', bad{k}), id, ...
                    sprintf('bad value #%d', k));
            end
        end

        function theErrorNamesTheFunction(testCase)
            try
                PipelineManager.createPipelineInfo('myFunction', 'Demo.', 'ramFactor', -2);
                testCase.verifyFail('Expected invalidRamFactor.');
            catch ME
                testCase.verifySubstring(ME.message, 'myFunction');
            end
        end

        function aDeclarationWithoutADataInputIsRefused(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.', 'ramFactor', 3);
            testCase.verifyError(@() PipelineManager.validateRamFactor(info, 'demo'), ...
                'Umitoolbox:PipelineManager:invalidRamFactor');

            info = PipelineManager.addInput(info, 'data', 'ImageTimeSeries', 'Input.', ...
                'position', 1, 'callType', 'positional', 'isData', true, ...
                'supportsFile', true, 'dataMode', 'either');
            PipelineManager.validateRamFactor(info, 'demo');      % now valid
        end

        function validationAcceptsInfoWithoutTheField(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.');
            legacy = rmfield(info, 'ramFactor');                  % a custom function from before the field
            testCase.verifyWarningFree(@() PipelineManager.validateRamFactor(legacy, 'demo'));
            testCase.verifyWarningFree(@() PipelineManager.validateRamFactor(info, 'demo'));
        end

        function aBrokenDeclarationStopsTheFunctionListWithAClearError(testCase)
            text = [ ...
                'function out = pmRamBroken(data, SaveFolder)' newline ...
                'if nargin == 1 && ischar(data) && strcmpi(data, ''pipelineInfo'')' newline ...
                '    out = PipelineManager.createPipelineInfo(mfilename, ''Broken.'');' newline ...
                '    out = PipelineManager.addInput(out, ''data'', ''ImageTimeSeries'', ''Input.'', ' ...
                '''position'', 1, ''callType'', ''positional'', ''isData'', true, ' ...
                '''supportsFile'', true, ''dataMode'', ''either'');' newline ...
                '    out.ramFactor = -3;' newline ...
                '    return' newline ...
                'end' newline ...
                'out = data;' newline ...
                'end' newline];
            folder = createAnalysisFixtureCategory(testCase.ProjectRoot, ...
                struct('name', 'pmRamBroken', 'source', '', 'text', text));
            testCase.addTeardown(@() removeAnalysisFixtureCategory(folder, testCase.ProjectRoot));

            testCase.verifyError(@() PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot), ...
                'Umitoolbox:PipelineManager:invalidRamFactor');
        end

        % ------------------------------------------------ resolution
        function anUndeclaredFunctionResolvesToTheDefault(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.');
            [factor, source] = PipelineManager.resolveRamFactor(info, 2.0);
            testCase.verifyEqual(factor, 2.0);
            testCase.verifyEqual(source, 'default');

            [factor, source] = PipelineManager.resolveRamFactor(rmfield(info, 'ramFactor'), 3.5);
            testCase.verifyEqual(factor, 3.5, 'info built before the field existed');
            testCase.verifyEqual(source, 'default');

            [factor, source] = PipelineManager.resolveRamFactor([], 2.0);
            testCase.verifyEqual([factor, string(source)], [2.0, "default"]);
        end

        function aDeclaredFactorResolvesToItself(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.', 'ramFactor', 5);
            [factor, source] = PipelineManager.resolveRamFactor(info, 2.0);
            testCase.verifyEqual(factor, 5);
            testCase.verifyEqual(source, 'declared');
        end

        function aDeclaredFactorBelowTheDefaultIsHonoured(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.', 'ramFactor', 1);
            [factor, source] = PipelineManager.resolveRamFactor(info, 2.0);
            testCase.verifyEqual([factor, string(source)], [1, "declared"]);
        end

        function theFitRuleIsExactAtTheBoundary(testCase)
            bytes = 1000;
            factor = 4;
            overhead = 0.15;
            avail = factor * bytes / (1 - overhead);              % exactly enough
            [fits, required] = PipelineManager.ramLoadFits(bytes, factor, avail, overhead);
            testCase.verifyEqual(required, factor * bytes + overhead * avail);
            testCase.verifyTrue(fits);

            fits = PipelineManager.ramLoadFits(bytes, factor, avail * (1 - 1e-9), overhead);
            testCase.verifyFalse(fits);
        end

        function theFitRuleMatchesTheBaselineFormula(testCase)
            % With the default factor the rule is the one PipelineManager always used.
            for avail = [1e3 1e4 1e6]
                for bytes = [10 500 5000]
                    baseline = avail >= bytes * 2.0 + 0.15 * avail;
                    testCase.verifyEqual( ...
                        PipelineManager.ramLoadFits(bytes, 2.0, avail, 0.15), baseline);
                end
            end
        end

        % ------------------------------------------------ Auto decision
        function anUndeclaredFunctionDecidesWithTheGlobalMultiplier(testCase)
            roomFor2 = testCase.availFor(2.5);        % 2.0 fits, 3.0 does not
            tooLittle = testCase.availFor(1.5);
            [decision, ~] = testCase.runAuto('pmRamPlain', roomFor2);
            testCase.verifyEqual(decision.mode, "RAM");
            testCase.verifySubstring(decision.estimate, 'factor 2');
            testCase.verifySubstring(decision.estimate, 'default multiplier');

            [decision, ~] = testCase.runAuto('pmRamPlain', tooLittle);
            testCase.verifyEqual(decision.mode, "FILE");
        end

        function aDeclaredFactorReplacesTheGlobalMultiplier(testCase)
            % pmRamDeclared declares 5: with room for 2.5x it must stay on file,
            % although the global multiplier (2.0) would have loaded it.
            [decision, ~] = testCase.runAuto('pmRamDeclared', testCase.availFor(3.5));
            testCase.verifyEqual(decision.mode, "FILE");
            testCase.verifySubstring(decision.estimate, 'factor 5');
            testCase.verifyMatches(decision.estimate, 'declared by "pmRamDeclared(_\d+)?"');

            [decision, ~] = testCase.runAuto('pmRamDeclared', testCase.availFor(5.5));
            testCase.verifyEqual(decision.mode, "RAM");
        end

        function theDecisionLogStatesFactorNeedAndFreeRam(testCase)
            avail = testCase.availFor(5.5);
            [decision, ~] = testCase.runAuto('pmRamDeclared', avail);
            need = (5 * testCase.FileBytes + testCase.OverheadPct * avail) / 2^30;
            testCase.verifySubstring(decision.estimate, sprintf('need %.1f GB', need));
            testCase.verifySubstring(decision.estimate, sprintf('free %.1f GB', avail / 2^30));
        end

        function theEstimateLineIsPrintedOnlyWhenRamVerboseIsOn(testCase)
            avail = testCase.availFor(5.5);
            pm = testCase.newManager();
            pm.addStep('pmRamDeclared', 'input', testCase.SourceFile);
            pm.ramVerbose = false;
            [text, ~] = testCase.executeWithRam(pm, avail);
            testCase.verifySubstring(text, '[RAM] pmRamDeclared');
            testCase.verifyEmpty(strfind(text, 'estimate:'), ...
                'The estimate line must stay hidden unless ramVerbose is true.');

            [decision, ~] = testCase.runAuto('pmRamDeclared', avail);
            testCase.verifySubstring(decision.estimate, 'estimate:');
        end

        % ------------------------------------------------ lookahead
        function theLookaheadSizesTheLoadByTheLargestFactorInTheWindow(testCase)
            % Step 1 declares nothing (2.0); step 2 only accepts RAM and declares 6.
            % The data loaded for step 1 stays resident through step 2.
            % Room for 4x: step 1 alone would fit, the window (6x) does not.
            [decision, msg] = testCase.runLookahead(testCase.availFor(4));
            testCase.verifyEqual(decision.mode, "RAM", 'lookahead loads anyway');
            testCase.verifyEqual(msg.id, 'PipelineManager:runPipelineOnFolder:RAMSafetyMarginExceeded');
            testCase.verifySubstring(msg.text, 'factor 6');
            testCase.verifyMatches(msg.text, 'declared by "pmRamNeedsRam(_\d+)?"');

            % Room for 7x: the window fits, no warning.
            [decision, msg] = testCase.runLookahead(testCase.availFor(7));
            testCase.verifyEqual(decision.mode, "RAM");
            testCase.verifyEmpty(msg.id);
        end

        function theDestinationFactorIsNotTakenFromAnotherStep(testCase)
            % Step 1 declares nothing (2.0); step 2 declares 5 but accepts files, so
            % it is not in the lookahead window. Room for 2.5x: step 1 loads.
            pm = testCase.newManager();
            id = pm.addStep('pmRamPlain', 'input', testCase.SourceFile);
            pm.addStep('pmRamDeclared', 'input', id);
            [text, ~] = testCase.executeWithRam(pm, testCase.availFor(2.5));
            decision = iDecisionOf(text, 'pmRamPlain');
            testCase.verifyEqual(decision.mode, "RAM");
            testCase.verifySubstring(decision.estimate, 'factor 2');
        end

        % ------------------------------------------------ plan estimate
        function theExecutionPlanEstimatesThePeakOfEachStep(testCase)
            % Declared factor 5 and the default 2.0, both on the one source file.
            pm = testCase.newManager();
            id = pm.addStep('pmRamPlain', 'input', testCase.SourceFile);
            pm.addStep('pmRamDeclared', 'input', id);
            plan = pm.getExecutionPlan();
            est = plan.ramEstimate;
            steps = est.steps;
            testCase.verifyEqual(height(steps), 2);
            testCase.verifyEqual(steps.ramFactor.', [testCase.DefaultFactor 5]);
            testCase.verifyEqual(steps.factorSource.', ["default" "declared"]);
            testCase.verifyEqual(steps.estimatedPeakGB.', ...
                [testCase.DefaultFactor 5] * testCase.FileBytes / 2^30, 'AbsTol', 1e-12);
            testCase.verifyEqual(est.basis.fileName, "green.dat");
            testCase.verifyEqual(est.basis.gigabytes, testCase.FileBytes / 2^30, 'AbsTol', 1e-12);
        end

        function theEstimateUsesTheGlobalMultiplierForUndeclaredSteps(testCase)
            pm = testCase.newManager();
            pm.ramSafetyDataMultiplier = 3.5;
            pm.addStep('pmRamPlain', 'input', testCase.SourceFile);
            est = pm.getRamEstimate();
            testCase.verifyEqual(est.steps.ramFactor, 3.5);
            testCase.verifyEqual(est.steps.estimatedPeakGB, 3.5 * testCase.FileBytes / 2^30, ...
                'AbsTol', 1e-12);
        end

        function theEstimateIsNaNWhenNoSourceFileExists(testCase)
            pm = testCase.newManager();
            pm.addStep('pmRamDeclared', 'input', testCase.SourceFile);
            delete(testCase.SourceFile);
            est = pm.getRamEstimate();
            testCase.verifyEqual(est.steps.ramFactor, 5);
            testCase.verifyTrue(isnan(est.steps.estimatedPeakGB));
            testCase.verifyEqual(est.basis.gigabytes, 0);
            testCase.verifyEqual(est.basis.fileName, "");
        end
    end

    methods
        function avail = availFor(testCase, factor)
            %AVAILFOR Available RAM at which exactly FACTOR times the file just fits.
            avail = factor * testCase.FileBytes / (1 - testCase.OverheadPct);
        end

        function [decision, lastMsg] = runAuto(testCase, funcName, availBytes)
            %RUNAUTO Run one step in Auto mode with injected RAM; return its RAM decision.
            pm = testCase.newManager();
            pm.addStep(funcName, 'input', testCase.SourceFile);
            [text, lastMsg] = testCase.executeWithRam(pm, availBytes);
            decision = iDecisionOf(text, funcName);
        end

        function [decision, lastMsg] = runLookahead(testCase, availBytes)
            pm = testCase.newManager();
            id = pm.addStep('pmRamPlain', 'input', testCase.SourceFile);
            pm.addStep('pmRamNeedsRam', 'input', id);
            [text, lastMsg] = testCase.executeWithRam(pm, availBytes);
            decision = iDecisionOf(text, 'pmRamPlain');
        end

        function pm = newManager(testCase)
            pm = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            pm.b_skipSteps = false;
            pm.ramMode = 'auto';
            pm.ramVerbose = true;
        end

        function [text, lastMsg] = executeWithRam(testCase, pm, availBytes) %#ok<INUSD> pm is used inside evalc
            testCase.assumeEqual(computer, 'PCWIN64', ...
                'RAM injection relies on shadowing the PCWIN64 memory() built-in.');
            mocksFolder = fullfile(testCase.ProjectRoot, ...
                'test', 'subFunc', 'calculateMaxChunkSize', 'mocks');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(mocksFolder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_MODE', 'fixed'));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_TOTAL', num2str(64 * 2^30, '%d')));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_AVAILABLE', num2str(availBytes, '%.0f')));

            lastwarn('');
            [text, result] = evalc( ...
                'pm.executePipeline(''LeafOutputPolicy'', ''transient'', ''PrintSummary'', false);');
            testCase.verifyEqual(result.status, "completed");
            [msgText, msgId] = lastwarn();
            lastMsg = struct('text', msgText, 'id', msgId);
        end
    end
end

function decision = iDecisionOf(text, stepName)
% The "[RAM] <step> | <input> | <MODE> | ..." line of the step's first RAM decision
% and the estimate line that follows it.
lines = splitlines(string(text));
decision = struct('mode', "", 'estimate', '');
for k = 1:numel(lines)
    parts = split(strtrim(lines(k)), " | ");
    if numel(parts) >= 3 && startsWith(parts(1), "[RAM] " + stepName)
        decision.mode = parts(3);
        if k < numel(lines) && contains(lines(k + 1), "estimate:")
            decision.estimate = char(strtrim(lines(k + 1)));
        end
        return
    end
end
end

function parserFolder = iCreateFixtureCategory(projectRoot)
% PipelineManager discovers functions under Analysis/: copy the fixtures into a
% temporary category there (createAnalysisFixtureCategory).
fixtureFolder = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
names = {'pmRamPlain', 'pmRamDeclared', 'pmRamNeedsRam'};
files = struct('name', names, 'source', fullfile(fixtureFolder, strcat(names, '.m')));
parserFolder = createAnalysisFixtureCategory(projectRoot, files);
end

function iRemoveFixtureCategory(parserFolder, projectRoot)
analysisFolder = fullfile(projectRoot, 'Analysis');
if ~startsWith(parserFolder, [analysisFolder filesep], 'IgnoreCase', true)
    error('Umitoolbox:TestPipelineManagerRamFactor:UnsafeCleanupPath', ...
        'Refusing to remove a folder outside Analysis.');
end
removeAnalysisFixtureCategory(parserFolder, projectRoot);
end
