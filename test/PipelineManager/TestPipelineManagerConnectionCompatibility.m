classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerConnectionCompatibility < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERCONNECTIONCOMPATIBILITY Connections are checked against the current declarations.
    %
    %   Wiring a step refuses an output that cannot feed an input (the types
    %   are disjoint and neither side is the UnknownDataType wildcard). A
    %   pipeline saved earlier keeps the types of the time it was saved, which
    %   a function may since have corrected, so the same rule is applied again
    %   to the current declarations when a pipeline is validated or loaded.
    %   One helper holds the rule, so wiring and validation cannot disagree.
    %
    %   Data is 2 x 3 x 4 (Y, X, T): non-square.

    properties
        ProjectRoot char
        SaveFolder char
        PipeFolder char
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
            testCase.PipeFolder = fixture.Folder;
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
        function theRuleIsTheWildcardOrAnIntersection(testCase)
            testCase.verifyTrue(PipelineManager.typesCompatible({'Image'}, {'Image', 'ProcessedData'}));
            testCase.verifyTrue(PipelineManager.typesCompatible('Image', 'Image'));
            testCase.verifyTrue(PipelineManager.typesCompatible({'UnknownDataType'}, {'ProcessedData'}));
            testCase.verifyTrue(PipelineManager.typesCompatible({'Image'}, {'UnknownDataType'}));
            testCase.verifyFalse(PipelineManager.typesCompatible({'ProcessedData'}, {'ImageTimeSeries'}));
            testCase.verifyFalse(PipelineManager.typesCompatible("Image", "ImageTimeSeries"));
        end

        function wiringAndValidationAgreeForEveryFunctionPair(testCase)
            pm0 = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            sources = iPorts(pm0.funcList, 'outputs');
            targets = iPorts(pm0.funcList, 'inputs');
            testCase.assertNotEmpty(sources);
            testCase.assertNotEmpty(targets);

            nChecked = 0;
            for iSrc = 1:numel(sources)
                pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
                try
                    tag = pm.addStep(sources(iSrc).function, 'input', 'green.dat');
                catch
                    continue
                end
                for iDst = 1:numel(targets)
                    if strcmp(targets(iDst).function, sources(iSrc).function)
                        continue
                    end
                    expected = PipelineManager.typesCompatible(sources(iSrc).types, targets(iDst).types);
                    try
                        pm.addStep(targets(iDst).function, 'input', [tag ':' sources(iSrc).port]);
                        accepted = true;
                    catch exception
                        if ~contains(exception.message, 'Incompatible types')
                            continue    % refused for another reason: not a type question
                        end
                        accepted = false;
                    end
                    nChecked = nChecked + 1;
                    testCase.verifyEqual(accepted, expected, sprintf('%s -> %s', ...
                        sources(iSrc).function, targets(iDst).function));
                end
                report = pm.diagnosePipeline();
                testCase.verifyFalse(any(contains(report.errors, 'produces') & contains(report.errors, 'accepts only')), ...
                    sprintf('validateGraph disagrees with wiring for %s: %s', ...
                    sources(iSrc).function, strjoin(report.errors, ' | ')));
            end
            testCase.verifyGreaterThan(nChecked, 100);
        end

        function aPipelineBuiltOnADeclarationThatWasCorrectedIsReported(testCase)
            % getDataFromROI -> calculateResponseFeatures is valid (UMT to UMT).
            % The saved step 2 is renamed to GSR, which refuses UMT, but keeps
            % the older input types: the pipeline then holds a connection that
            % was accepted when it was saved.
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            tag = pm.addStep('getDataFromROI', 'input', 'green.dat');
            pm.addStep('calculateResponseFeatures', 'input', [tag ':outData']);
            pipeFile = fullfile(testCase.PipeFolder, 'stale.pipe');
            pm.savePipe(pipeFile);

            loaded = load(pipeFile, 'pipeStruct', '-mat');
            pipeStruct = loaded.pipeStruct;
            idx = find(arrayfun(@(n) isfield(n, 'info') && isfield(n.info, 'name') && ...
                strcmp(char(string(n.info.name)), 'calculateResponseFeatures'), pipeStruct.nodes));
            testCase.assertNumElements(idx, 1);
            for fieldName = {'name', 'tag'}
                if isfield(pipeStruct.nodes, fieldName{1})
                    pipeStruct.nodes(idx).(fieldName{1}) = strrep( ...
                        char(string(pipeStruct.nodes(idx).(fieldName{1}))), ...
                        'calculateResponseFeatures', 'GSR');
                end
            end
            pipeStruct.nodes(idx).info.name = 'GSR';
            if isfield(pipeStruct, 'savedFuncName')
                saved = string(pipeStruct.savedFuncName(:));
                saved(saved == "calculateResponseFeatures") = "GSR";
                pipeStruct.savedFuncName = saved;
            end
            save(pipeFile, 'pipeStruct', '-mat');

            restored = PipelineManager(testCase.SaveFolder, '', testCase.ProjectRoot);
            restored.loadPipe(pipeFile);
            report = restored.diagnosePipeline();

            testCase.verifyFalse(report.isValid);
            testCase.verifyTrue(report.hasInvalidBlocking);
            msg = strjoin(report.errors, ' | ');
            testCase.verifySubstring(msg, 'produces UMT data');
            testCase.verifySubstring(msg, 'accepts only image time-series data');
            testCase.verifySubstring(msg, 'getDataFromROI');
            testCase.verifySubstring(msg, 'GSR');
            testCase.verifyEqual(numel(restored.nodes), 3, 'the connection is kept, not deleted');

            % The graph view colors nodes from nodeStatus: both steps of the
            % connection are blocking-invalid and carry the message.
            status = report.nodeStatus;
            for fcn = ["getDataFromROI", "GSR"]
                row = status(status.functionName == fcn, :);
                testCase.assertEqual(height(row), 1, char(fcn));
                testCase.verifyEqual(row.status, "invalid_blocking", char(fcn));
                testCase.verifySubstring(strjoin(string(row.messages{1}), ' | '), ...
                    'accepts only image time-series data', char(fcn));
            end
        end

        function aValidPipelineProducesNoNewMessage(testCase)
            pm = PipelineManager({testCase.SaveFolder}, {'Missing'}, testCase.ProjectRoot);
            tag = pm.addStep('GSR', 'input', 'green.dat');
            pm.addStep('getDataFromROI', 'input', [tag ':outData']);
            report = pm.diagnosePipeline();
            testCase.verifyEmpty(report.errors);
        end
    end
end

function ports = iPorts(funcList, kind)
%IPORTS First DATA port of each function: function, port name, types.
ports = struct('function', {}, 'port', {}, 'types', {});
for k = 1:numel(funcList)
    info = funcList(k).info;
    if ~isfield(info, kind) || isempty(info.(kind))
        continue
    end
    list = info.(kind);
    isData = arrayfun(@(x) isfield(x, 'isData') && ~isempty(x.isData) && logical(x.isData), list);
    if ~any(isData)
        continue
    end
    first = list(find(isData, 1));
    ports(end+1) = struct('function', funcList(k).name, 'port', char(string(first.name)), ...
        'types', {cellstr(string(first.type))}); %#ok<AGROW>
end
end
