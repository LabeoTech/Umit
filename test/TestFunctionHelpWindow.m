classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestFunctionHelpWindow < matlab.unittest.TestCase
    %TESTFUNCTIONHELPWINDOW The Function help window and the tree's documentation menu.
    %
    %   openFunctionHelpWindow shows the local page of a function in one reusable
    %   window and falls back to the online page in the browser when the local
    %   page is not available. attachFunctionDocMenu gives a tree node an "Open
    %   documentation" context menu only when the function declares a page.
    %   The browser is replaced by a recorder, so no browser is ever opened.

    properties
        Docs char
        Calls cell = {}
    end

    methods (TestMethodSetup)
        function createDocsTree(testCase)
            root = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            testCase.Docs = fullfile(root, 'docs');
            fcns = fullfile(testCase.Docs, 'documentation', 'userDocs', 'fcns');
            mkdir(fcns);
            for name = {'One', 'Two'}
                fid = fopen(fullfile(fcns, [name{1} '.html']), 'w');
                fprintf(fid, '---\npermalink: /documentation/userDocs/fcns/%s.html\n---\n<html><body><h2>%s</h2></body></html>\n', ...
                    name{1}, name{1});
                fclose(fid);
            end
            mkdir(fullfile(testCase.Docs, 'documentation', 'assets', 'css'));
            for name = {'light', 'dark'}
                fid = fopen(fullfile(testCase.Docs, 'documentation', 'assets', 'css', ['help-' name{1} '.css']), 'w');
                fprintf(fid, '/* %s */ body { margin: 0; }\n', name{1});
                fclose(fid);
            end
            testCase.Calls = {};
            testCase.addTeardown(@() iCloseHelpWindows());
        end
    end

    methods (Test)
        function showsTheStagedPageInOneReusableWindow(testCase)
            [mode, fig] = openFunctionHelpWindow('One', 'documentation/userDocs/fcns/One.html', [], ...
                'DocsRoot', testCase.Docs, 'Visible', false, 'BrowserFcn', @testCase.record);

            testCase.verifyEqual(mode, 'window');
            testCase.verifyEqual(fig.Tag, 'UmitFunctionHelp');
            testCase.verifyEqual(fig.Name, 'Function help - One');
            firstFolder = fig.UserData.stageFolder;
            testCase.verifyTrue(isfile(fig.UserData.html.HTMLSource));
            testCase.verifySubstring(fileread(fig.UserData.html.HTMLSource), '<h2>One</h2>');
            testCase.verifyEmpty(testCase.Calls, 'A local page does not open the browser.');

            [~, fig2] = openFunctionHelpWindow('Two', 'documentation/userDocs/fcns/Two.html', [], ...
                'DocsRoot', testCase.Docs, 'Visible', false, 'BrowserFcn', @testCase.record);

            testCase.verifyEqual(fig2, fig, 'The same window is reused.');
            testCase.verifyEqual(numel(findall(groot, 'Type', 'figure', 'Tag', 'UmitFunctionHelp')), 1);
            testCase.verifySubstring(fileread(fig.UserData.html.HTMLSource), '<h2>Two</h2>');
            testCase.verifyFalse(isfolder(firstFolder), 'The previous staged page is removed.');

            lastFolder = fig.UserData.stageFolder;
            fig.CloseRequestFcn(fig, []);
            testCase.verifyFalse(isvalid(fig));
            testCase.verifyFalse(isfolder(lastFolder), 'Closing removes the staged page.');
        end

        function thePageUsesTheSiteStylesheetOfTheTheme(testCase)
            page = 'documentation/userDocs/fcns/One.html';
            [~, dark] = openFunctionHelpWindow('One', page, [], 'DocsRoot', testCase.Docs, ...
                'Visible', false, 'BrowserFcn', @testCase.record, 'Theme', 'dark');
            testCase.verifyEqual(dark.UserData.themeMode, 'dark');
            stage = fileparts(dark.UserData.html.HTMLSource);
            testCase.verifySubstring(fileread(fullfile(stage, 'help-theme.css')), '/* dark */');
            testCase.verifySubstring(fileread(dark.UserData.html.HTMLSource), 'href="help-theme.css"');

            [~, light] = openFunctionHelpWindow('One', page, [], 'DocsRoot', testCase.Docs, ...
                'Visible', false, 'BrowserFcn', @testCase.record, 'Theme', 'light');
            testCase.verifyFalse(isvalid(dark), 'A window built in another theme is rebuilt.');
            testCase.verifyEqual(light.UserData.themeMode, 'light');
            testCase.verifySubstring(fileread(fullfile(fileparts(light.UserData.html.HTMLSource), ...
                'help-theme.css')), '/* light */');
            testCase.verifyEqual(numel(findall(groot, 'Type', 'figure', 'Tag', 'UmitFunctionHelp')), 1);

            [~, plain] = openFunctionHelpWindow('One', page, [], 'DocsRoot', testCase.Docs, ...
                'Visible', false, 'BrowserFcn', @testCase.record, 'Theme', 'none');
            testCase.verifyFalse(contains(fileread(plain.UserData.html.HTMLSource), 'help-theme.css'));
        end

        function theAutomaticThemeFollowsTheUmitSetting(testCase)
            [mode, fig] = openFunctionHelpWindow('One', 'documentation/userDocs/fcns/One.html', [], ...
                'DocsRoot', testCase.Docs, 'Visible', false, 'BrowserFcn', @testCase.record);

            testCase.verifyEqual(mode, 'window');
            testCase.verifyTrue(ismember(fig.UserData.themeMode, {'light', 'dark'}));
        end

        function aDeclaredPageThatIsNotLocalOpensTheOnlinePage(testCase)
            noDocs = fullfile(testCase.Docs, 'missing');
            mode = openFunctionHelpWindow('One', 'documentation/userDocs/fcns/One.html', [], ...
                'DocsRoot', noDocs, 'Visible', false, 'BrowserFcn', @testCase.record);

            testCase.verifyEqual(mode, 'browser');
            testCase.verifyEqual(testCase.Calls, ...
                {'https://labeotech.github.io/Umit/documentation/userDocs/fcns/One.html'});
            testCase.verifyEmpty(findall(groot, 'Type', 'figure', 'Tag', 'UmitFunctionHelp'));
        end

        function aPageMissingFromTheLocalDocsWarnsAndOpensTheOnlinePage(testCase)
            testCase.verifyWarning(@() openFunctionHelpWindow('Three', ...
                'documentation/userDocs/fcns/Three.html', [], 'DocsRoot', testCase.Docs, ...
                'Visible', false, 'BrowserFcn', @testCase.record), ...
                'Umitoolbox:openFunctionHelpWindow:fallback');
            testCase.verifyEqual(numel(testCase.Calls), 1);
            testCase.verifyEmpty(findall(groot, 'Type', 'figure', 'Tag', 'UmitFunctionHelp'), ...
                'A window that never showed a page is not left behind.');
        end

        function noDeclaredPageOpensNothing(testCase)
            mode = openFunctionHelpWindow('One', '', [], 'DocsRoot', testCase.Docs, ...
                'Visible', false, 'BrowserFcn', @testCase.record);

            testCase.verifyEqual(mode, 'none');
            testCase.verifyEmpty(testCase.Calls);
        end

        function webLinksOfThePageOpenInTheBrowser(testCase)
            [~, fig] = openFunctionHelpWindow('One', 'documentation/userDocs/fcns/One.html', [], ...
                'DocsRoot', testCase.Docs, 'Visible', false, 'BrowserFcn', @testCase.record);
            html = fig.UserData.html;

            html.HTMLEventReceivedFcn(html, struct('HTMLEventName', 'openUrl', ...
                'HTMLEventData', 'https://doi.org/10.1/x'));
            html.HTMLEventReceivedFcn(html, struct('HTMLEventName', 'openUrl', ...
                'HTMLEventData', 'file:///C:/secret.txt'));
            html.HTMLEventReceivedFcn(html, struct('HTMLEventName', 'other', ...
                'HTMLEventData', 'https://example.org'));

            testCase.verifyEqual(testCase.Calls, {'https://doi.org/10.1/x'}, ...
                'Only http(s) addresses of the openUrl event reach the browser.');
        end

        function theTreeMenuFollowsWhatTheFunctionOffers(testCase)
            fig = uifigure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));
            tree = uitree(fig);
            withPage = uitreenode(tree, 'Text', 'GSR');
            withoutPage = uitreenode(tree, 'Text', 'run_BloodFlow');
            infoWith = PipelineManager.setDocPage( ...
                PipelineManager.createPipelineInfo('GSR', 'x'), 'documentation/userDocs/fcns/GSR.html');
            infoWithout = PipelineManager.createPipelineInfo('run_BloodFlow', '');
            infoDescription = PipelineManager.createPipelineInfo('run_BloodFlow', 'Estimate blood flow.');
            descriptionOnly = uitreenode(tree, 'Text', 'run_BloodFlow2');

            menu = attachFunctionDocMenu(fig, withPage, 'GSR', infoWith);
            noMenu = attachFunctionDocMenu(fig, withoutPage, 'run_BloodFlow', infoWithout);
            descriptionMenu = attachFunctionDocMenu(fig, descriptionOnly, 'run_BloodFlow2', infoDescription);

            testCase.verifyNotEmpty(menu);
            testCase.verifyEqual(withPage.ContextMenu, menu);
            testCase.verifyEqual(menu.Tag, 'FunctionDocMenu');
            testCase.verifyEqual(menu.Children.Text, 'Open documentation');
            testCase.verifyEqual(descriptionOnly.ContextMenu, descriptionMenu);
            testCase.verifyEqual(descriptionMenu.Children.Text, 'Show description', ...
                'A function without a page offers its description.');
            testCase.verifyEmpty(noMenu);
            testCase.verifyEmpty(withoutPage.ContextMenu, ...
                'Neither a page nor a description: nothing is offered.');
            testCase.verifySubstring(char(string(tree.Tooltip)), 'Right-click a function', ...
                'The tree tells the user that the menu exists.');
        end

        function noTreeTooltipWhenNoFunctionOffersAnything(testCase)
            fig = uifigure('Visible', 'off');
            testCase.addTeardown(@() delete(fig));
            tree = uitree(fig);
            node = uitreenode(tree, 'Text', 'run_BloodFlow');

            attachFunctionDocMenu(fig, node, 'run_BloodFlow', ...
                PipelineManager.createPipelineInfo('run_BloodFlow', ''));

            testCase.verifyEmpty(char(string(tree.Tooltip)));
        end

        function aFunctionWithoutAPageShowsItsDescription(testCase)
            [mode, fig] = openFunctionHelpWindow('run_BloodFlow', '', [], ...
                'Description', 'Estimate blood flow from <speckle> & more.', ...
                'DocsRoot', testCase.Docs, 'Visible', false, 'BrowserFcn', @testCase.record, ...
                'Theme', 'light');

            testCase.verifyEqual(mode, 'window');
            testCase.verifyEmpty(testCase.Calls, 'There is no online page to open.');
            text = fileread(fig.UserData.html.HTMLSource);
            testCase.verifySubstring(text, '<h2>run_BloodFlow</h2>');
            testCase.verifySubstring(text, 'Estimate blood flow from &lt;speckle&gt; &amp; more.', ...
                'The description is escaped.');
            testCase.verifySubstring(text, 'help-theme.css', 'It is styled like the pages.');
            testCase.verifyEqual(char(fig.UserData.browserButton.Enable), 'off', ...
                '"Open in browser" is disabled without an online page.');

            % The next function with a page switches the button on again.
            [~, fig2] = openFunctionHelpWindow('One', 'documentation/userDocs/fcns/One.html', [], ...
                'DocsRoot', testCase.Docs, 'Visible', false, 'BrowserFcn', @testCase.record, 'Theme', 'light');
            testCase.verifyEqual(char(fig2.UserData.browserButton.Enable), 'on');
        end

        function aDescriptionWorksWithoutTheDocsFolder(testCase)
            noDocs = fullfile(testCase.Docs, 'missing');
            [mode, fig] = openFunctionHelpWindow('run_BloodFlow', '', [], 'Description', 'Plain text.', ...
                'DocsRoot', noDocs, 'Visible', false, 'BrowserFcn', @testCase.record, 'Theme', 'light');

            testCase.verifyEqual(mode, 'window');
            testCase.verifySubstring(fileread(fig.UserData.html.HTMLSource), 'Plain text.');
            testCase.verifyEmpty(testCase.Calls);
        end
    end

    methods
        function record(testCase, url)
            testCase.Calls{end+1} = url;
        end
    end
end

function iCloseHelpWindows()
for fig = findall(groot, 'Type', 'figure', 'Tag', 'UmitFunctionHelp')'
    if isstruct(fig.UserData) && isfield(fig.UserData, 'stageFolder') && isfolder(fig.UserData.stageFolder)
        rmdir(fig.UserData.stageFolder, 's');
    end
    delete(fig);
end
end
