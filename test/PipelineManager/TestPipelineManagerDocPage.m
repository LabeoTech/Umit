classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestPipelineManagerDocPage < matlab.unittest.TestCase
    %TESTPIPELINEMANAGERDOCPAGE The online documentation page a function declares.
    %
    %   PipelineManager.setDocPage validates the page path, docUrl builds the
    %   address, and a guard makes sure every function in Analysis/ either
    %   declares a page that exists in docs/ (with a matching permalink) or is
    %   on a short allowlist. PipelineManagerTool offers "Open documentation"
    %   only for a function that declares a page.

    properties
        ProjectRoot char
    end

    properties (Constant)
        % Functions allowed without a page, with the reason. Add a page to
        % docs/ and declare it rather than extending this list.
        PageAllowlist = { ...
            'correctMotionArtifact', 'no documentation page yet'; ...
            'run_BloodFlow',         'no documentation page yet'; ...
            'run_SpeckleContrast',   'no documentation page yet'}
    end

    methods (TestClassSetup)
        function resolveProjectRoot(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
        end
    end

    methods (Test)
        function aFunctionDeclaresNoPageByDefault(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.');
            testCase.verifyEqual(info.docPage, '');
            testCase.verifyEqual(PipelineManager.docUrl(info), '');
        end

        function setDocPageStoresThePageAndBuildsTheAddress(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.');
            info = PipelineManager.setDocPage(info, ' documentation/userDocs/fcns/GSR.html ');

            testCase.verifyEqual(info.docPage, 'documentation/userDocs/fcns/GSR.html');
            testCase.verifyEqual(PipelineManager.docUrl(info), ...
                'https://labeotech.github.io/Umit/documentation/userDocs/fcns/GSR.html');
        end

        function setDocPageRefusesAnInvalidPage(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.');
            id = 'Umitoolbox:PipelineManager:invalidDocPage';
            for badPage = {'/documentation/x.html', 'documentation/x.htm', '../secret.html', ...
                    'documentation/../x.html', 'a b.html', 'http://example.com/x.html', ...
                    'x', ''}
                testCase.verifyError(@() PipelineManager.setDocPage(info, badPage{1}), id, ...
                    ['"' badPage{1} '"']);
            end
        end

        function docUrlIgnoresInfoBuiltBeforeTheField(testCase)
            info = PipelineManager.createPipelineInfo('demo', 'Demo function.');
            legacy = rmfield(info, 'docPage');      % a custom function with an old pipelineInfo
            testCase.verifyEqual(PipelineManager.docUrl(legacy), '');
            testCase.verifyEqual(PipelineManager.docUrl([]), '');
        end

        function everyAnalysisFunctionDeclaresAPageThatExists(testCase)
            saveFolder = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            pm = PipelineManager({saveFolder}, {'Missing'}, testCase.ProjectRoot);
            allowedNames = testCase.PageAllowlist(:, 1);
            docsRoot = fullfile(testCase.ProjectRoot, 'docs');

            for k = 1:numel(pm.funcList)
                name = pm.funcList(k).name;
                info = pm.funcList(k).info;
                declared = isfield(info, 'docPage') && ~isempty(info.docPage);
                if ~declared
                    testCase.verifyTrue(any(strcmp(name, allowedNames)), ...
                        [name ' declares no documentation page (PipelineManager.setDocPage).']);
                    continue
                end
                testCase.verifyFalse(any(strcmp(name, allowedNames)), ...
                    [name ' declares a page: remove it from the allowlist.']);
                pageFile = fullfile(docsRoot, strrep(info.docPage, '/', filesep));
                testCase.verifyTrue(isfile(pageFile), ...
                    sprintf('%s: documentation page "%s" does not exist.', name, info.docPage));
                if isfile(pageFile)
                    head = fileread(pageFile);
                    token = regexp(head(1:min(end, 600)), 'permalink:\s*(\S+)', 'tokens', 'once');
                    testCase.verifyNotEmpty(token, [name ': the page has no permalink.']);
                    if ~isempty(token)
                        testCase.verifyEqual(token{1}, ['/' info.docPage], ...
                            [name ': docPage must equal the page permalink without the leading slash.']);
                    end
                end
            end
        end
    end
end
