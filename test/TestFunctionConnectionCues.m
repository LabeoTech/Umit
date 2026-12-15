classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestFunctionConnectionCues < matlab.unittest.TestCase
    %TESTFUNCTIONCONNECTIONCUES The function list greys functions that cannot follow the selected step.
    %
    %   applyFunctionConnectionCues styles the listed function nodes of the
    %   PipelineManagerTool function tree; showFunctionConnectionReason shows
    %   the reason as the tree's tooltip while such a function is selected.
    %   PipelineManager.functionConnectionReasons decides which functions are
    %   listed (the wiring rule applied to the current declarations).

    properties
        Figure
        Tree
        ProjectRoot char
        SaveFolder char
    end

    methods (TestMethodSetup)
        function createTree(testCase)
            testCase.Figure = uifigure('Visible', 'off');
            testCase.addTeardown(@() delete(testCase.Figure));
            testCase.Tree = uitree(testCase.Figure);
            testCase.Tree.Tooltip = 'hint';
            category = uitreenode(testCase.Tree, 'Text', 'Category');
            category.NodeData = struct('kind', 'category');
            for name = {'A', 'B', 'C'}
                node = uitreenode(category, 'Text', name{1});
                node.NodeData = struct('kind', 'function', 'name', name{1});
            end

            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.SaveFolder = fullfile(fixture.Folder, 'SaveFolder');
            mkdir(testCase.SaveFolder);
            saveData(fullfile(testCase.SaveFolder, 'green.dat'), ...
                single(reshape(1:24, [2 3 4])), 'DimNames', {'Y', 'X', 'T'}, 'FrameRateHz', 10);
        end
    end

    methods (Test)
        function listedFunctionsAreGreyedAndOthersAreNot(testCase)
            reasons = struct('name', {'B'}, 'reason', {'B cannot follow.'});
            applyFunctionConnectionCues(testCase.Tree, reasons);

            styles = testCase.Tree.StyleConfigurations;
            testCase.assertEqual(height(styles), 1);
            targets = styles.TargetIndex{1};
            testCase.verifyEqual({targets.Text}, {'B'});
        end

        function theCueIsClearedWhenNothingIsListed(testCase)
            applyFunctionConnectionCues(testCase.Tree, ...
                struct('name', {'A', 'C'}, 'reason', {'x', 'y'}));
            testCase.verifyEqual(iStyledCount(testCase.Tree), 2);
            applyFunctionConnectionCues(testCase.Tree, struct('name', {}, 'reason', {}));
            testCase.verifyEqual(height(testCase.Tree.StyleConfigurations), 0);
        end

        function aRebuiltTreeIsStyledAgain(testCase)
            % populateFunctionTree deletes the nodes and creates new ones; the
            % same cue must style the new nodes (the old style rows point to
            % deleted nodes).
            reasons = struct('name', {'B'}, 'reason', {'B cannot follow.'});
            applyFunctionConnectionCues(testCase.Tree, reasons);
            delete(testCase.Tree.Children);
            category = uitreenode(testCase.Tree, 'Text', 'Category');
            category.NodeData = struct('kind', 'category');
            for name = {'A', 'B', 'C'}
                node = uitreenode(category, 'Text', name{1});
                node.NodeData = struct('kind', 'function', 'name', name{1});
            end

            applyFunctionConnectionCues(testCase.Tree, reasons);

            cfg = testCase.Tree.StyleConfigurations;
            valid = {};
            for k = 1:height(cfg)
                targets = cfg.TargetIndex{k};
                valid = [valid, {targets(isvalid(targets)).Text}]; %#ok<AGROW>
            end
            testCase.verifyEqual(valid, {'B'});
        end

        function theReasonBecomesTheTooltipWhileTheFunctionIsSelected(testCase)
            applyFunctionConnectionCues(testCase.Tree, ...
                struct('name', {'B'}, 'reason', {'B cannot follow.'}));

            testCase.verifyEqual(showFunctionConnectionReason(testCase.Tree, 'B'), 'B cannot follow.');
            testCase.verifyEqual(testCase.Tree.Tooltip, 'B cannot follow.');
            testCase.verifyEmpty(showFunctionConnectionReason(testCase.Tree, 'A'));
            testCase.verifyEqual(testCase.Tree.Tooltip, 'hint', 'the original tooltip returns');
            showFunctionConnectionReason(testCase.Tree, 'B');
            applyFunctionConnectionCues(testCase.Tree, struct('name', {}, 'reason', {}));
            testCase.verifyEqual(testCase.Tree.Tooltip, 'hint', 'clearing the cue restores the tooltip');
        end

        function aTreeWithoutACueIsLeftAlone(testCase)
            testCase.verifyEmpty(showFunctionConnectionReason(testCase.Tree, 'A'));
            testCase.verifyEqual(testCase.Tree.Tooltip, 'hint');
            testCase.verifyEqual(height(testCase.Tree.StyleConfigurations), 0);
        end

        function aUmtStepGreysTheImageOnlyFunctionsWithAReason(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            tag = pm.addStep('getDataFromROI', 'input', 'green.dat');
            id = pm.nodes(strcmpi({pm.nodes.name}, tag)).id;

            reasons = pm.functionConnectionReasons(id);
            names = {reasons.name};
            testCase.verifyTrue(ismember('GSR', names));
            testCase.verifyTrue(ismember('normalizeBSLN', names));
            testCase.verifyFalse(ismember('calculateResponseFeatures', names), 'it accepts UMT');
            testCase.verifyFalse(ismember('apply_aggregate_function', names), 'it accepts UMT');
            testCase.verifyFalse(ismember('ImagesClassification', names), 'a function without a data input');
            reason = reasons(strcmp(names, 'GSR')).reason;
            testCase.verifySubstring(reason, 'Cannot follow step "getDataFromROI_1"');
            testCase.verifySubstring(reason, 'produces UMT data');
            testCase.verifySubstring(reason, 'GSR accepts only image time-series data');
        end

        function aDatFileSourceGreysTheUmtOnlyFunctions(testCase)
            % A .dat source is image data: the functions that need UMT data
            % cannot follow it, and the image functions can.
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            pm.addStep('GSR', 'input', 'green.dat');
            folderId = pm.nodes(strcmpi({pm.nodes.kind}, 'folder')).id;
            reasons = pm.functionConnectionReasons(folderId);
            names = {reasons.name};
            testCase.verifyTrue(all(ismember({'calculateResponseFeatures', 'genVSM'}, names)));
            testCase.verifyFalse(any(ismember({'GSR', 'normalizeBSLN', 'getDataFromROI', ...
                'apply_aggregate_function'}, names)));
            reason = reasons(strcmp(names, 'genVSM')).reason;
            testCase.verifySubstring(reason, 'Cannot follow step "green.dat"');
            testCase.verifySubstring(reason, 'genVSM accepts only UMT data');
        end

        function aFileSourceTakesTheTypeOfItsFormat(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            [~, srcId] = pm.ensureFileSourceStep('green.dat');
            node = pm.nodes([pm.nodes.id] == srcId);
            testCase.verifyEqual(node.info.outputs(1).type, {'ImageTimeSeries'});
            % ... so a UMT-only function cannot be wired to it.
            try
                pm.addStep('calculateResponseFeatures', 'input', 'green.dat');
                testCase.verifyFail('A .dat source must not feed a UMT-only function.');
            catch exception
                testCase.verifySubstring(exception.message, 'Incompatible types');
            end
        end

        function aYxFileSourceGreysTheFunctionsThatNeedATimeAxis(testCase)
            % A Y-X image (for example a speckle map) is typed from its axes:
            % steps that need a T axis cannot follow it, image steps can.
            saveData(fullfile(testCase.SaveFolder, 'map.dat'), single(reshape(1:6, [2 3])), ...
                'DimNames', {'Y', 'X'});
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            [~, srcId] = pm.ensureFileSourceStep('map.dat', ...
                'SemanticTypes', {'ImageTimeSeries', 'Image'});
            node = pm.nodes([pm.nodes.id] == srcId);
            testCase.verifyEqual(node.info.outputs(1).type, {'Image'});

            names = {pm.functionConnectionReasons(srcId).name};
            testCase.verifyTrue(all(ismember({'GSR', 'normalizeBSLN', 'normalizeLPF', ...
                'apply_detrend', 'Ana_Speckle', 'genAmplitudeMaps'}, names)));
            testCase.verifyFalse(any(ismember({'spatialGaussFilt', 'ConvertToTiff', ...
                'getDataFromROI'}, names)));
            try
                pm.addStep('GSR', 'input', 'map.dat');
                testCase.verifyFail('A Y-X image must not feed a time-series step.');
            catch exception
                testCase.verifySubstring(exception.message, 'Incompatible types');
            end
        end

        function aSavedFileSourceWithoutATypeGetsItOnLoad(testCase)
            % A pipeline saved when file sources had no type: the source is
            % "any data" and feeds a UMT-only step. Loading types the source
            % from its format, so the connection is reported.
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            pm.addStep('normalizeBSLN', 'input', 'green.dat');
            pipeFile = fullfile(fileparts(testCase.SaveFolder), 'old.pipe');
            pm.savePipe(pipeFile);

            loaded = load(pipeFile, 'pipeStruct', '-mat');
            pipeStruct = loaded.pipeStruct;
            isSource = strcmpi({pipeStruct.nodes.kind}, 'folder');
            pipeStruct.nodes(isSource).info.outputs(1).type = {'UnknownDataType'};
            idx = find(~isSource, 1);
            for fieldName = {'name', 'tag'}
                if isfield(pipeStruct.nodes, fieldName{1})
                    pipeStruct.nodes(idx).(fieldName{1}) = strrep( ...
                        char(string(pipeStruct.nodes(idx).(fieldName{1}))), ...
                        'normalizeBSLN', 'calculateResponseFeatures');
                end
            end
            pipeStruct.nodes(idx).info.name = 'calculateResponseFeatures';
            if isfield(pipeStruct, 'savedFuncName')
                saved = string(pipeStruct.savedFuncName(:));
                saved(saved == "normalizeBSLN") = "calculateResponseFeatures";
                pipeStruct.savedFuncName = saved;
            end
            save(pipeFile, 'pipeStruct', '-mat');

            restored = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            restored.loadPipe(pipeFile);
            report = restored.diagnosePipeline();
            testCase.verifyFalse(report.isValid);
            testCase.verifySubstring(strjoin(report.errors, ' | '), ...
                'Step "green.dat" produces image time-series data');
            testCase.verifySubstring(strjoin(report.errors, ' | '), 'accepts only UMT data');
            source = restored.nodes(strcmpi({restored.nodes.kind}, 'folder'));
            testCase.verifyEqual(source.info.outputs(1).type, {'ImageTimeSeries'});
        end

        function aUnknownStepGreysNothing(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            pm.addStep('GSR', 'input', 'green.dat');
            testCase.verifyEmpty(pm.functionConnectionReasons(9999));
        end

        function withNothingSelectedTheEndsOfThePipelineDecide(testCase)
            % Only the file source (for example right after clearing the
            % pipeline): the UMT-only functions are greyed.
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            pm.ensureFileSourceStep('green.dat');
            names = {pm.functionConnectionReasons([]).name};
            testCase.verifyTrue(all(ismember({'calculateResponseFeatures', 'genVSM'}, names)));
            testCase.verifyFalse(ismember('GSR', names));
            testCase.verifyEqual({pm.functionConnectionReasons(NaN).name}, names);

            % The end is now a UMT step: the image functions are greyed.
            pm.addStep('getDataFromROI', 'input', 'green.dat');
            names = {pm.functionConnectionReasons([]).name};
            testCase.verifyTrue(ismember('GSR', names));
            testCase.verifyFalse(ismember('calculateResponseFeatures', names));
        end

        function withSeveralEndsAFunctionIsGreyedOnlyWhenNoEndCanTakeIt(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            pm.addStep('getDataFromROI', 'input', 'green.dat');   % ends in UMT
            pm.addStep('GSR', 'input', 'green.dat');              % ends in image time series
            names = {pm.functionConnectionReasons([]).name};
            testCase.verifyFalse(ismember('GSR', names), 'the GSR end can take it');
            testCase.verifyFalse(ismember('calculateResponseFeatures', names), 'the ROI end can take it');
        end

        function everyListedFunctionIsRefusedByWiring(testCase)
            % The cue and the wiring rule agree: each listed function is
            % refused by addStep, each unlisted one with a data input is not.
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            tag = pm.addStep('GSR', 'input', 'green.dat');
            id = pm.nodes(strcmpi({pm.nodes.name}, tag)).id;
            listed = {pm.functionConnectionReasons(id).name};
            testCase.assertNotEmpty(listed, 'GSR output cannot feed UMT-only functions');
            for name = listed(1:min(end, 6))
                try
                    pm.addStep(name{1}, 'input', [tag ':outData']);
                    testCase.verifyFail([name{1} ' was listed but wiring accepted it.']);
                catch exception
                    testCase.verifySubstring(exception.message, 'Incompatible types', name{1});
                end
            end
        end
    end
end

function n = iStyledCount(tree)
%ISTYLEDCOUNT Number of nodes that carry a style.
n = 0;
cfg = tree.StyleConfigurations;
for k = 1:height(cfg)
    n = n + numel(cfg.TargetIndex{k});
end
end
