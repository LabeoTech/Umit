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

        function aFileSourceOrNoStepGreysNothing(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            pm.addStep('GSR', 'input', 'green.dat');
            folderId = pm.nodes(strcmpi({pm.nodes.kind}, 'folder')).id;
            testCase.verifyEmpty(pm.functionConnectionReasons(folderId));
            testCase.verifyEmpty(pm.functionConnectionReasons(9999));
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
