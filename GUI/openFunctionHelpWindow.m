function [mode, figureHandle] = openFunctionHelpWindow(funcName, docPage, callerFigure, opts)
%OPENFUNCTIONHELPWINDOW Show the documentation page of a function in a help window.
%
%   openFunctionHelpWindow(funcName, docPage, callerFigure)
%   [mode, figureHandle] = openFunctionHelpWindow(..., 'DocsRoot', folder)
%
%   Opens (or reuses) one separate, non-modal "Function help" window that
%   shows the local documentation page of the function, so it can be read
%   offline next to PipelineManagerTool and replaced by the page of another
%   function. The page is prepared by stageDocPage (front matter removed,
%   images and scripts copied beside it); links to other pages and to the web
%   open in the system browser.
%
%   When the local page is not available (the docs folder is not shipped with
%   the app, the page is missing, or it cannot be prepared) the online page
%   is opened in the system browser instead.
%
%   Inputs:
%       funcName     - name of the function (window title).
%       docPage      - page path relative to the site, from the function's
%                      pipelineInfo (PipelineManager.setDocPage). Empty: nothing
%                      is opened.
%       callerFigure - figure of the calling app, used to place the window.
%
%   Name-Value options:
%       DocsRoot   - folder holding documentation/ (default: the docs folder of
%                    the repository or of the deployed application).
%       Visible    - false creates the window hidden (tests). Default true.
%       BrowserFcn - function handle called with the online address when the
%                    page has to open in the browser. Default
%                    @(url) web(url, '-browser').
%       Description - text shown, as a small themed page, when docPage is empty
%                    (a function without a documentation page: its
%                    pipelineInfo description). Nothing is shown when both are
%                    empty; "Open in browser" is disabled for such a page.
%       Theme      - 'auto' (default: the umIT light/dark theme, like every
%                    other window), 'light', 'dark' or 'none' (unstyled page).
%                    The page then uses the site's stylesheet (stageDocPage);
%                    a window built in another theme is rebuilt.
%
%   Outputs:
%       mode         - 'window' (shown in the help window), 'browser'
%                      (opened online) or 'none' (no page declared).
%       figureHandle - the help window ([] unless mode is 'window').
%
%   See also stageDocPage, attachFunctionDocMenu, PipelineManager.setDocPage.

arguments
    funcName
    docPage
    callerFigure = []
    opts.DocsRoot = ''
    opts.Visible (1,1) logical = true
    opts.BrowserFcn = @(url) web(url, '-browser')
    opts.Theme (1,:) char {mustBeMember(opts.Theme, {'auto', 'light', 'dark', 'none'})} = 'auto'
    opts.Description = ''
end

mode = 'none';
figureHandle = [];
funcName = char(string(funcName));
docPage = strtrim(char(string(docPage)));
description = strtrim(char(string(opts.Description)));

% A function without a documentation page shows its pipelineInfo description
% instead (nothing to open online); with neither there is nothing to show.
isDescription = isempty(docPage);
if isDescription && isempty(description)
    return
end
onlineUrl = '';
if ~isDescription
    onlineUrl = [PipelineManager.docsBaseUrl '/' docPage];
end

docsRoot = char(string(opts.DocsRoot));
if isempty(docsRoot)
    probe = docPage;
    if isDescription
        probe = 'documentation/assets/css/help-light.css';      % only the stylesheet is needed
    end
    docsRoot = iFindDocsRoot(probe);
end

createdHere = false;
try
    if isempty(docsRoot) && ~isDescription
        error('Umitoolbox:openFunctionHelpWindow:noLocalDocs', 'No local documentation folder.');
    end
    themeMode = opts.Theme;
    if strcmp(themeMode, 'auto')
        themeMode = iUmitThemeMode();
    end

    figureHandle = findall(groot, 'Type', 'figure', 'Tag', 'UmitFunctionHelp');
    if ~isempty(figureHandle) && ~strcmp(figureHandle(1).UserData.themeMode, themeMode)
        iClose(figureHandle(1));        % the theme changed: rebuild the window in it
        figureHandle = [];
    end
    if isempty(figureHandle)
        figureHandle = iCreateWindow(callerFigure, opts.Visible, opts.BrowserFcn, themeMode);
        createdHere = true;
    else
        figureHandle = figureHandle(1);
    end
    data = figureHandle.UserData;

    [stagedFile, stageFolder] = stageDocPage(docPage, docsRoot, PipelineManager.docsBaseUrl, ...
        'StageFolder', fullfile(tempdir, ['umit_help_' iUniqueTag()]), 'Theme', themeMode, ...
        'Title', funcName, 'Description', description);
    oldFolder = data.stageFolder;
    data.stageFolder = stageFolder;
    data.onlineUrl = onlineUrl;
    figureHandle.UserData = data;
    data.browserButton.Enable = iOnOff(~isempty(onlineUrl));
    data.html.HTMLSource = stagedFile;
    data.title.Text = funcName;
    figureHandle.Name = ['Function help - ' funcName];
    iDeleteStage(oldFolder);
    if opts.Visible
        figure(figureHandle);
    end
    mode = 'window';
catch exception
    if createdHere && ~isempty(figureHandle) && isvalid(figureHandle)
        delete(figureHandle);       % a window that never showed a page
    end
    figureHandle = [];
    if isDescription
        mode = 'none';          % no online page to fall back to
        warning('Umitoolbox:openFunctionHelpWindow:descriptionFailed', ...
            'The description of %s could not be shown (%s).', funcName, exception.message);
        return
    end
    mode = 'browser';
    opts.BrowserFcn(onlineUrl);
    if ~strcmp(exception.identifier, 'Umitoolbox:openFunctionHelpWindow:noLocalDocs')
        warning('Umitoolbox:openFunctionHelpWindow:fallback', ...
            'The local help page of %s could not be shown (%s). Opened the online page instead.', ...
            funcName, exception.message);
    end
end
end

function text = iOnOff(tf)
%IONOFF 'on' or 'off' for a logical.
text = 'off';
if tf
    text = 'on';
end
end

function mode = iUmitThemeMode()
%IUMITTHEMEMODE 'light' or 'dark', as initializeUmitTheme decides it for a new window.
mode = 'light';
try
    nativeMode = getNativeThemeMode();
    if ~isempty(nativeMode)
        mode = nativeMode;
    else
        mode = getUmitTheme();
    end
catch
    % Keep the light page theme.
end
if ~ismember(mode, {'light', 'dark'})
    mode = 'light';
end
end

function figureHandle = iCreateWindow(callerFigure, visible, browserFcn, themeMode)
%ICREATEWINDOW Build the help window: title row (name, "Open in browser") and the page.
figureHandle = uifigure('Name', 'Function help', 'Tag', 'UmitFunctionHelp', ...
    'Position', [100 100 900 720], 'Visible', 'off');
grid = uigridlayout(figureHandle, [2 1], 'RowHeight', {36, '1x'}, ...
    'Padding', [8 8 8 8], 'RowSpacing', 6);
top = uigridlayout(grid, [1 2], 'ColumnWidth', {'1x', 150}, 'Padding', [0 0 0 0]);
top.Layout.Row = 1;
titleLabel = uilabel(top, 'Text', '', 'FontWeight', 'bold', 'FontSize', 14);
titleLabel.Layout.Column = 1;
browserButton = uibutton(top, 'push', 'Text', 'Open in browser');
browserButton.Layout.Column = 2;
html = uihtml(grid);
html.Layout.Row = 2;
html.HTMLEventReceivedFcn = @(~, event) iOnHtmlEvent(event, browserFcn);

figureHandle.UserData = struct('html', html, 'title', titleLabel, ...
    'browserButton', browserButton, 'stageFolder', '', 'onlineUrl', '', ...
    'themeMode', themeMode);
browserButton.ButtonPushedFcn = @(~, ~) browserFcn(figureHandle.UserData.onlineUrl);
figureHandle.CloseRequestFcn = @(src, ~) iClose(src);

initializeUmitTheme(figureHandle);
if ~isempty(callerFigure) && isvalid(callerFigure)
    try
        placeAppInsideCaller(callerFigure, figureHandle, 'top-right');
    catch
        % Placement is cosmetic.
    end
end
fitFigureToScreen(figureHandle);
if visible
    figureHandle.Visible = 'on';
end
end

function iOnHtmlEvent(event, browserFcn)
%IONHTMLEVENT Links of the page: open web addresses in the system browser.
if strcmp(event.HTMLEventName, 'openUrl')
    url = char(string(event.HTMLEventData));
    if startsWith(url, {'http://', 'https://'})
        browserFcn(url);
    end
end
end

function iClose(figureHandle)
%ICLOSE Remove the staged page and close the window.
if isstruct(figureHandle.UserData) && isfield(figureHandle.UserData, 'stageFolder')
    iDeleteStage(figureHandle.UserData.stageFolder);
end
delete(figureHandle);
end

function iDeleteStage(folder)
%IDELETESTAGE Delete a staging folder, only when it is one of ours under tempdir.
if ~isempty(folder) && isfolder(folder) && startsWith(folder, tempdir) && ...
        contains(folder, 'umit_help_')
    try
        rmdir(folder, 's');
    catch
        % A locked file is left for the system temp cleanup.
    end
end
end

function tag = iUniqueTag()
[~, tag] = fileparts(tempname);
end

function root = iFindDocsRoot(docPage)
%IFINDDOCSROOT The docs folder that holds the page: repository or deployed application.
candidates = {};
classFile = which('PipelineManager');
if ~isempty(classFile)
    candidates{end+1} = fullfile(fileparts(fileparts(classFile)), 'docs');
end
if isdeployed
    candidates{end+1} = fullfile(ctfroot, 'docs');
    candidates{end+1} = fullfile(ctfroot, 'Umit', 'docs');
end
root = '';
for k = 1:numel(candidates)
    if isfile(fullfile(candidates{k}, strrep(docPage, '/', filesep)))
        root = candidates{k};
        return
    end
end
end
