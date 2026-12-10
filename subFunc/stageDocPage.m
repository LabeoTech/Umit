function [stagedFile, stageFolder] = stageDocPage(docPage, docsRoot, baseUrl, options)
%STAGEDOCPAGE Prepare one documentation page so an HTML component can show it offline.
%
%   [stagedFile, stageFolder] = stageDocPage(docPage, docsRoot, baseUrl)
%   [stagedFile, stageFolder] = stageDocPage(..., 'StageFolder', folder, 'Theme', 'dark')
%
%   The documentation pages are written for the Jekyll site: they start with a
%   front matter block and refer to images and scripts by paths relative to
%   their place in the site (../../assets/...). A uihtml component refuses
%   URLs and serves only files inside the folder tree of its page, so the page
%   is copied to a staging folder first:
%       - the front matter is removed;
%       - every relative src="..." that exists under docsRoot is copied to
%         <stageFolder>/res/<path relative to docsRoot> and the attribute is
%         rewritten to it (only the files the page uses are copied);
%       - every relative link to another page becomes the page's online address
%         (baseUrl + path), and every http(s) link is routed to MATLAB through
%         the 'openUrl' event of the component, so it opens in the system
%         browser instead of replacing the page; #anchors work in place;
%       - with a Theme, the site's own stylesheet is linked so the page looks
%         like the online documentation (see below).
%
%   Theme. docsRoot/documentation/assets/css/help-light.css and help-dark.css
%   are copies of the site's compiled just-the-docs stylesheets (refreshed by
%   docs/_scripts/updateHelpTheme.m). The chosen one is staged beside the page
%   (its url(...) icons are staged like any other resource) and the page body
%   is wrapped in the theme's content container. The site's sidebar, search
%   box, header and footer are not part of a page and are not shown. When the
%   stylesheet is missing the page is staged unstyled, without an error.
%
%   Inputs:
%       docPage  - page path relative to the site, as in pipelineInfo
%                  (for example 'documentation/userDocs/fcns/GSR.html').
%       docsRoot - folder of the site sources (the repository's docs folder).
%       baseUrl  - online site address, without a trailing slash.
%
%   Name-Value options:
%       StageFolder - existing or new folder to stage into. Default: a new
%                     folder under tempdir. A previous staging in it is
%                     replaced.
%       Theme       - 'none' (default), 'light' or 'dark'.
%       Title, Description - for a function without a documentation page:
%                     call with docPage '' and the page is a heading (Title)
%                     and a paragraph (Description, HTML-escaped), themed like
%                     any other page. docsRoot may then be '' (an unstyled page).
%
%   Outputs:
%       stagedFile  - the HTML file to give to uihtml.HTMLSource.
%       stageFolder - the staging folder (delete it when the page is closed).
%
%   Errors: Umitoolbox:stageDocPage:pageNotFound when the page is not under
%   docsRoot.
%
%   See also openFunctionHelpWindow, PipelineManager.setDocPage.

arguments
    docPage
    docsRoot
    baseUrl
    options.StageFolder = ''
    options.Theme (1,:) char {mustBeMember(options.Theme, {'none', 'light', 'dark'})} = 'none'
    options.Title = ''
    options.Description = ''
end

docPage = char(string(docPage));
docsRoot = char(string(docsRoot));
baseUrl = regexprep(char(string(baseUrl)), '/+$', '');
theme = options.Theme;

% Without a page (docPage empty) a small page is built from Title and
% Description, for a function that has no documentation page.
isDescriptionPage = isempty(docPage);
if isDescriptionPage
    if isempty(strtrim(char(string(options.Description))))
        error('Umitoolbox:stageDocPage:nothingToShow', ...
            'No documentation page and no description were given.');
    end
    sourceFile = fullfile(docsRoot, 'description.html');
else
    sourceFile = fullfile(docsRoot, strrep(docPage, '/', filesep));
    if ~isfile(sourceFile)
        error('Umitoolbox:stageDocPage:pageNotFound', ...
            'The documentation page "%s" was not found under "%s".', docPage, docsRoot);
    end
end

stageFolder = char(string(options.StageFolder));
if isempty(stageFolder)
    stageFolder = tempname(tempdir);
end
if isfolder(stageFolder)
    rmdir(stageFolder, 's');
end
mkdir(stageFolder);

if isDescriptionPage
    text = ['<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>' ...
        iEscapeHtml(options.Title) '</title></head><body><h2>' iEscapeHtml(options.Title) ...
        '</h2><p>' iEscapeHtml(strtrim(char(string(options.Description)))) '</p></body></html>' newline];
else
    text = fileread(sourceFile, 'Encoding', 'UTF-8');
    % Front matter: a leading block between two --- lines.
    text = regexprep(text, '(?s)^\s*---[ \t]*\r?\n.*?\r?\n---[ \t]*\r?\n', '', 'once');
end

docsRootCanonical = iCanonical(docsRoot);
pageFolder = fileparts(sourceFile);
pageUrlFolder = fileparts(docPage);       % '/'-separated, relative to the site root

% ---- Resources (src="...") ------------------------------------------------
text = iMapTokens(text, '\ssrc="([^"]+)"', @(reference) iStageResource(reference, pageFolder));

% ---- Links (href="...") ---------------------------------------------------
text = iMapTokens(text, '<a(?:\s[^>]*?)?\shref="([^"]+)"', @iRewriteLink);

% ---- Theme: the site's stylesheet and its content container -------------------
themeFile = fullfile(docsRoot, 'documentation', 'assets', 'css', ['help-' theme '.css']);
if ~strcmp(theme, 'none') && ~isempty(docsRoot) && isfile(themeFile)
    css = fileread(themeFile, 'Encoding', 'UTF-8');
    css = iMapTokens(css, 'url\(\s*["'']?([^"'')]+)["'']?\s*\)', ...
        @(reference) iStageResource(reference, fileparts(themeFile)));
    fid = fopen(fullfile(stageFolder, 'help-theme.css'), 'w', 'n', 'UTF-8');
    fprintf(fid, '%s', css);
    fclose(fid);

    link = '<link rel="stylesheet" href="help-theme.css">';
    if isempty(regexp(text, '</head>', 'once'))
        text = [link newline text];
    else
        text = regexprep(text, '</head>', [link '</head>'], 'once');
    end
    opening = '<div class="main-content-wrap"><div class="main-content">';
    if isempty(regexp(text, '<body[^>]*>', 'once'))
        text = [opening text '</div></div>'];
    else
        text = regexprep(text, '(<body[^>]*>)', ['$1' opening], 'once');
        text = regexprep(text, '</body>', '</div></div></body>', 'once');
    end
end

% ---- Bridge: open web links in the system browser ---------------------------
bridge = [ ...
    '<script>' newline ...
    'function setup(htmlComponent) {' newline ...
    '  document.addEventListener("click", function (e) {' newline ...
    '    var a = e.target.closest ? e.target.closest("a[href]") : null;' newline ...
    '    if (!a) { return; }' newline ...
    '    var href = a.getAttribute("href");' newline ...
    '    if (href && /^https?:/i.test(href)) {' newline ...
    '      e.preventDefault();' newline ...
    '      htmlComponent.sendEventToMATLAB("openUrl", href);' newline ...
    '    }' newline ...
    '  });' newline ...
    '}' newline ...
    '</script>' newline];
iBody = regexp(text, '</body>', 'once', 'start');
if isempty(iBody)
    text = [text newline bridge];
else
    text = [text(1:iBody-1) bridge text(iBody:end)];
end

stagedFile = fullfile(stageFolder, 'index.html');
fid = fopen(stagedFile, 'w', 'n', 'UTF-8');
if fid < 0
    error('Umitoolbox:stageDocPage:cannotWrite', 'Cannot write "%s".', stagedFile);
end
fprintf(fid, '%s', text);
fclose(fid);

    function rewritten = iStageResource(reference, baseFolder)
        %ISTAGERESOURCE Copy a relative resource under the stage and return its new reference.
        %   The reference is resolved from BASEFOLDER (the page's or the stylesheet's folder).
        rewritten = reference;
        if ~isempty(regexp(reference, '^(https?:|data:|//|#)', 'once'))
            return
        end
        clean = regexprep(reference, '[?#].*$', '');
        resourceFile = iCanonical(fullfile(baseFolder, strrep(clean, '/', filesep)));
        prefix = [docsRootCanonical filesep];
        if ~startsWith(resourceFile, prefix, 'IgnoreCase', true) || ~isfile(resourceFile)
            return          % outside the site or missing: leave as is
        end
        relativePath = resourceFile(numel(prefix)+1:end);
        target = fullfile(stageFolder, 'res', relativePath);
        if ~isfolder(fileparts(target))
            mkdir(fileparts(target));
        end
        copyfile(resourceFile, target, 'f');
        rewritten = ['res/' strrep(relativePath, filesep, '/')];
    end

    function rewritten = iRewriteLink(link)
        %IREWRITELINK Relative link to another page -> its online address.
        rewritten = link;
        if isempty(link) || link(1) == '#' || ...
                ~isempty(regexp(link, '^(https?:|mailto:|data:|//)', 'once'))
            return
        end
        rewritten = iResolveUrl(baseUrl, pageUrlFolder, link);
    end
end

function text = iEscapeHtml(text)
%IESCAPEHTML Escape text for HTML content.
text = char(string(text));
text = strrep(text, '&', '&amp;');
text = strrep(text, '<', '&lt;');
text = strrep(text, '>', '&gt;');
text = strrep(text, '"', '&quot;');
end

function text = iMapTokens(text, pattern, mapFcn)
%IMAPTOKENS Replace the first token of every match of PATTERN by mapFcn(token).
[~, extents] = regexp(text, pattern, 'match', 'tokenExtents');
for k = numel(extents):-1:1
    e = extents{k}(1, :);
    text = [text(1:e(1)-1) mapFcn(text(e(1):e(2))) text(e(2)+1:end)];
end
end

function path = iCanonical(path)
%ICANONICAL Absolute path with "." and ".." segments collapsed (no Java).
path = char(path);
isUnc = startsWith(path, '\\');
parts = regexp(path, '[\\/]+', 'split');
out = {};
for k = 1:numel(parts)
    switch parts{k}
        case {'', '.'}
            if k == 1, out{end+1} = ''; end %#ok<AGROW>
        case '..'
            if numel(out) > 1, out(end) = []; end
        otherwise
            out{end+1} = parts{k}; %#ok<AGROW>
    end
end
path = strjoin(out, filesep);
if isUnc
    path = [filesep path];
end
end

function url = iResolveUrl(baseUrl, pageUrlFolder, link)
%IRESOLVEURL Online address of a relative link found in a page of pageUrlFolder.
segments = [strsplit(pageUrlFolder, '/'), strsplit(regexprep(link, '[?#].*$', ''), '/')];
suffix = regexp(link, '[?#].*$', 'match', 'once');
out = {};
for k = 1:numel(segments)
    switch segments{k}
        case {'', '.'}
        case '..'
            if ~isempty(out), out(end) = []; end
        otherwise
            out{end+1} = segments{k}; %#ok<AGROW>
    end
end
url = [baseUrl '/' strjoin(out, '/') suffix];
end
