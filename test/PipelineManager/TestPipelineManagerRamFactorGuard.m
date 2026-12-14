classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerRamFactorGuard < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERRAMFACTORGUARD No Analysis function may skip the memory model silently.
    %
    %   A function whose DATA input PipelineManager may hand over as an in-RAM
    %   array (dataMode 'either' or 'ram') either declares a ramFactor in its
    %   pipelineInfo (PipelineManager.createPipelineInfo(..., 'ramFactor', F))
    %   or is on the allowlist below with the reason. Without a declaration
    %   PipelineManager sizes the load with its global multiplier, which is
    %   wrong for most functions (GSR needs 5x, the multiplier is 2x). Measure
    %   the function with the RAM benchmark and declare the factor rather than
    %   extending the allowlist.

    properties
        ProjectRoot char
    end

    properties (Constant)
        % Functions allowed without a ramFactor, with the reason.
        RamFactorAllowlist = { ...
            'HemoCorrection',   'not measured yet: benchmark fixtures exist, the measurement is pending'; ...
            'genRetinotopyMaps', 'not measured yet: benchmark fixtures exist, the measurement is pending'}
    end

    methods (TestClassSetup)
        function resolveProjectRoot(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
        end
    end

    methods (Test)
        function everyRamCapableFunctionDeclaresAFactorOrIsAllowlisted(testCase)
            saveFolder = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            pm = PipelineManager({saveFolder}, {'Missing'}, testCase.ProjectRoot);
            allowedNames = testCase.RamFactorAllowlist(:, 1);

            nChecked = 0;
            for k = 1:numel(pm.funcList)
                name = pm.funcList(k).name;
                info = pm.funcList(k).info;
                if ~iHasRamCapableDataInput(info)
                    continue
                end
                nChecked = nChecked + 1;
                declared = isfield(info, 'ramFactor') && ~isempty(info.ramFactor);
                if declared
                    testCase.verifyFalse(any(strcmp(name, allowedNames)), ...
                        [name ' declares a ramFactor: remove it from the allowlist.']);
                else
                    testCase.verifyTrue(any(strcmp(name, allowedNames)), ...
                        [name ' can receive its DATA input in RAM but declares no ramFactor ' ...
                         '(PipelineManager.createPipelineInfo ''ramFactor''). Measure it with the ' ...
                         'RAM benchmark, or allowlist it here with the reason.']);
                end
            end
            testCase.verifyGreaterThan(nChecked, 0, 'The guard checked no function.');
        end

        function everyAllowlistedFunctionStillExists(testCase)
            saveFolder = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            pm = PipelineManager({saveFolder}, {'Missing'}, testCase.ProjectRoot);
            known = {pm.funcList.name};
            for k = 1:size(testCase.RamFactorAllowlist, 1)
                testCase.verifyTrue(any(strcmp(testCase.RamFactorAllowlist{k, 1}, known)), ...
                    [testCase.RamFactorAllowlist{k, 1} ' is allowlisted but is not an Analysis function.']);
            end
        end
    end
end

function tf = iHasRamCapableDataInput(info)
tf = false;
if ~isfield(info, 'inputs') || isempty(info.inputs)
    return
end
for k = 1:numel(info.inputs)
    in = info.inputs(k);
    if isfield(in, 'isData') && ~isempty(in.isData) && logical(in.isData) && ...
            isfield(in, 'dataMode') && ~strcmpi(char(string(in.dataMode)), 'file')
        tf = true;
        return
    end
end
end
