classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestStageDocPage < matlab.unittest.TestCase
    %TESTSTAGEDOCPAGE Preparing a documentation page for the in-app help window.
    %
    %   stageDocPage copies a Jekyll page (front matter, paths relative to the
    %   site) to a staging folder an HTML component can show. A synthetic docs
    %   tree checks every rule; the real GSR page is checked once for the
    %   resources it needs.

    properties
        Docs char
        Out char
    end

    methods (TestMethodSetup)
        function createDocsTree(testCase)
            root = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            testCase.Docs = fullfile(root, 'docs');
            testCase.Out = fullfile(root, 'stage');
            fcns = fullfile(testCase.Docs, 'documentation', 'userDocs', 'fcns');
            mkdir(fcns);
            mkdir(fullfile(testCase.Docs, 'documentation', 'assets', 'img'));
            iWrite(fullfile(testCase.Docs, 'documentation', 'assets', 'img', 'eq.png'), 'PNGDATA');
            iWrite(fullfile(testCase.Docs, 'documentation', 'collapsible.js'), 'var x = 1;');
            iWrite(fullfile(testCase.Docs, 'documentation', 'outside.png'), 'OUTSIDE');
            % Site stylesheets as the help window keeps them (icon urls relative to the css folder).
            mkdir(fullfile(testCase.Docs, 'documentation', 'assets', 'css'));
            iWrite(fullfile(testCase.Docs, 'documentation', 'assets', 'icon-plus.png'), 'PLUS');
            for name = {'light', 'dark'}
                iWrite(fullfile(testCase.Docs, 'documentation', 'assets', 'css', ['help-' name{1} '.css']), ...
                    ['/* ' name{1} ' */ body { color: #000; } ' ...
                     '.iconplus { background-image: url("../icon-plus.png"); } ' ...
                     '.gone { background: url(../missing.png); } .inline { background: url(data:image/png;base64,AAAA); }']);
            end
            page = [ ...
                '---' newline 'permalink: /documentation/userDocs/fcns/Demo.html' newline ...
                'title: Demo' newline '---' newline ...
                '<!DOCTYPE html><html><head><meta charset="utf-8"></head><body>' newline ...
                '<h2>Demo \x00e9 caf\x00e9</h2>' newline ...
                '<img src="../../assets/img/eq.png"><img src="../../assets/img/missing.png">' newline ...
                '<script src="../../collapsible.js"></script>' newline ...
                '<a href="https://doi.org/10.1/x">doi</a>' newline ...
                '<a class="x" href="Other.html">same folder</a>' newline ...
                '<a href="../apps/ROImanager.html#top">apps</a>' newline ...
                '<a href="#refs">anchor</a>' newline ...
                '<a href="mailto:a@b.c">mail</a>' newline ...
                '</body></html>' newline];
            page = strrep(page, '\x00e9', char(233));
            fid = fopen(fullfile(fcns, 'Demo.html'), 'w', 'n', 'UTF-8');
            fprintf(fid, '%s', page);
            fclose(fid);
        end
    end

    methods (Test)
        function stagesThePageWithoutFrontMatter(testCase)
            [file, folder] = stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org/site', 'StageFolder', testCase.Out);

            testCase.verifyEqual(folder, testCase.Out);
            testCase.verifyTrue(isfile(file));
            text = fileread(file, 'Encoding', 'UTF-8');
            testCase.verifyTrue(startsWith(strtrim(text), '<!DOCTYPE html>'), ...
                'The page starts at its own doctype: no front matter.');
            testCase.verifyFalse(contains(text, 'permalink:'));
            testCase.verifySubstring(text, ['Demo ' char(233) ' caf' char(233)]);
        end

        function copiesOnlyTheResourcesThePageUsesAndRewritesThem(testCase)
            [file, folder] = stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org/site', 'StageFolder', testCase.Out);
            text = fileread(file);

            testCase.verifySubstring(text, 'src="res/documentation/assets/img/eq.png"');
            testCase.verifySubstring(text, 'src="res/documentation/collapsible.js"');
            testCase.verifyTrue(isfile(fullfile(folder, 'res', 'documentation', 'assets', 'img', 'eq.png')));
            testCase.verifyTrue(isfile(fullfile(folder, 'res', 'documentation', 'collapsible.js')));
            testCase.verifyFalse(isfile(fullfile(folder, 'res', 'documentation', 'outside.png')), ...
                'A file the page does not use is not copied.');
            testCase.verifySubstring(text, 'src="../../assets/img/missing.png"');
        end

        function sendsLinksToTheBrowserAndKeepsAnchors(testCase)
            [file, ~] = stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org/site/', 'StageFolder', testCase.Out);
            text = fileread(file);

            testCase.verifySubstring(text, 'href="https://doi.org/10.1/x"');
            testCase.verifySubstring(text, ...
                'href="https://example.org/site/documentation/userDocs/fcns/Other.html"');
            testCase.verifySubstring(text, ...
                'href="https://example.org/site/documentation/userDocs/apps/ROImanager.html#top"');
            testCase.verifySubstring(text, 'href="#refs"');
            testCase.verifySubstring(text, 'href="mailto:a@b.c"');
            testCase.verifySubstring(text, 'sendEventToMATLAB("openUrl"');
            testCase.verifyLessThan(strfind(text, 'sendEventToMATLAB'), strfind(text, '</body>'), ...
                'The bridge script is inside the page.');
        end

        function restagingReplacesThePreviousStage(testCase)
            [~, folder] = stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org', 'StageFolder', testCase.Out);
            iWrite(fullfile(folder, 'leftover.txt'), 'old');

            stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org', 'StageFolder', testCase.Out);

            testCase.verifyFalse(isfile(fullfile(folder, 'leftover.txt')));
        end

        function aThemeLinksTheSiteStylesheetAndWrapsTheContent(testCase)
            [file, folder] = stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org', 'StageFolder', testCase.Out, 'Theme', 'light');
            text = fileread(file);

            testCase.verifySubstring(text, '<link rel="stylesheet" href="help-theme.css"></head>');
            testCase.verifySubstring(text, '<body><div class="main-content-wrap"><div class="main-content">');
            testCase.verifySubstring(text, '</div></div><script>', 'The wrapper closes before the bridge script.');
            css = fileread(fullfile(folder, 'help-theme.css'));
            testCase.verifySubstring(css, '/* light */');
            testCase.verifySubstring(css, 'url("res/documentation/assets/icon-plus.png")', ...
                'The icon url is staged and rewritten.');
            testCase.verifyTrue(isfile(fullfile(folder, 'res', 'documentation', 'assets', 'icon-plus.png')));
            testCase.verifySubstring(css, 'url(../missing.png)', 'A url that does not exist is left alone.');
            testCase.verifySubstring(css, 'url(data:image/png;base64,AAAA)', 'A data url is left alone.');
        end

        function theDarkThemeStagesTheDarkStylesheet(testCase)
            [~, folder] = stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org', 'StageFolder', testCase.Out, 'Theme', 'dark');

            testCase.verifySubstring(fileread(fullfile(folder, 'help-theme.css')), '/* dark */');
        end

        function noThemeOrNoStylesheetStagesAnUnstyledPage(testCase)
            [file, folder] = stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org', 'StageFolder', testCase.Out);
            testCase.verifyFalse(contains(fileread(file), 'help-theme.css'));
            testCase.verifyFalse(isfile(fullfile(folder, 'help-theme.css')));

            delete(fullfile(testCase.Docs, 'documentation', 'assets', 'css', 'help-light.css'));
            [file, folder] = stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org', 'StageFolder', testCase.Out, 'Theme', 'light');
            testCase.verifyFalse(contains(fileread(file), 'help-theme.css'), ...
                'A missing stylesheet is not an error.');
            testCase.verifyFalse(isfile(fullfile(folder, 'help-theme.css')));

            testCase.verifyError(@() stageDocPage('documentation/userDocs/fcns/Demo.html', ...
                testCase.Docs, 'https://example.org', 'Theme', 'sepia'), 'MATLAB:validators:mustBeMember');
        end

        function theRealStylesheetsAreStagedWithTheirIcons(testCase)
            docs = fullfile(extractBefore(fileparts(mfilename('fullpath')), [filesep 'test']), 'docs');
            testCase.assumeTrue(isfile(fullfile(docs, 'documentation', 'assets', 'css', 'help-light.css')), ...
                'The help stylesheets are not part of this checkout.');

            for theme = {'light', 'dark'}
                [~, folder] = stageDocPage('documentation/userDocs/fcns/GSR.html', docs, ...
                    'https://labeotech.github.io/Umit', 'StageFolder', ...
                    fullfile(testCase.Out, theme{1}), 'Theme', theme{1});
                css = fileread(fullfile(folder, 'help-theme.css'));
                testCase.verifyTrue(isfile(fullfile(folder, 'res', 'documentation', 'assets', 'icon-plus.png')), theme{1});
                testCase.verifyTrue(isfile(fullfile(folder, 'res', 'documentation', 'assets', 'icon-minus.png')), theme{1});
                testCase.verifyFalse(contains(css, '../../documentation/assets/'), ...
                    'No icon url still points outside the stage.');
            end
        end

        function aDescriptionPageIsBuiltFromTitleAndText(testCase)
            [file, folder] = stageDocPage('', testCase.Docs, 'https://example.org', ...
                'StageFolder', testCase.Out, 'Theme', 'dark', ...
                'Title', 'run_<X>', 'Description', '  Flow & contrast "K".  ');
            text = fileread(file);

            testCase.verifySubstring(text, '<h2>run_&lt;X&gt;</h2>');
            testCase.verifySubstring(text, '<p>Flow &amp; contrast &quot;K&quot;.</p>');
            testCase.verifySubstring(text, 'href="help-theme.css"');
            testCase.verifySubstring(text, '<div class="main-content-wrap">');
            testCase.verifySubstring(text, 'sendEventToMATLAB("openUrl"');
            testCase.verifyTrue(isfile(fullfile(folder, 'help-theme.css')));
        end

        function aDescriptionPageNeedsNoDocsFolder(testCase)
            [file, folder] = stageDocPage('', '', 'https://example.org', ...
                'StageFolder', testCase.Out, 'Theme', 'light', 'Title', 'f', 'Description', 'Text.');

            testCase.verifySubstring(fileread(file), '<p>Text.</p>');
            testCase.verifyFalse(contains(fileread(file), 'help-theme.css'), 'No stylesheet without docs.');
            testCase.verifyFalse(isfile(fullfile(folder, 'help-theme.css')));
        end

        function noPageAndNoDescriptionIsAnError(testCase)
            testCase.verifyError(@() stageDocPage('', testCase.Docs, 'https://example.org', ...
                'Title', 'f', 'Description', '   '), 'Umitoolbox:stageDocPage:nothingToShow');
        end

        function aMissingPageIsAnError(testCase)
            testCase.verifyError(@() stageDocPage('documentation/userDocs/fcns/None.html', ...
                testCase.Docs, 'https://example.org', 'StageFolder', testCase.Out), ...
                'Umitoolbox:stageDocPage:pageNotFound');
        end

        function theGsrPageGetsItsImagesAndScript(testCase)
            docs = fullfile(extractBefore(fileparts(mfilename('fullpath')), [filesep 'test']), 'docs');
            testCase.assumeTrue(isfile(fullfile(docs, 'documentation', 'userDocs', 'fcns', 'GSR.html')), ...
                'The docs folder is not part of this checkout.');

            [file, folder] = stageDocPage('documentation/userDocs/fcns/GSR.html', ...
                docs, 'https://labeotech.github.io/Umit', 'StageFolder', fullfile(testCase.Out, 'gsr'));
            text = fileread(file, 'Encoding', 'UTF-8');

            references = regexp(text, '\ssrc="(res/[^"]+)"', 'tokens');
            testCase.verifyGreaterThanOrEqual(numel(references), 4, ...
                'Three equation images and the collapsible script.');
            for k = 1:numel(references)
                testCase.verifyTrue(isfile(fullfile(folder, strrep(references{k}{1}, '/', filesep))), ...
                    references{k}{1});
            end
            testCase.verifyFalse(contains(text, '../../'), 'No path points outside the stage.');
        end
    end
end

function iWrite(file, text)
fid = fopen(file, 'w');
fwrite(fid, text);
fclose(fid);
end
