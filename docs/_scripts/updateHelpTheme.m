function updateHelpTheme(siteFolder)
%UPDATEHELPTHEME Refresh the help window's copies of the site stylesheet.
%
%   updateHelpTheme
%   updateHelpTheme(siteFolder)
%
%   The in-app Function help window (openFunctionHelpWindow) shows a
%   documentation page with the same stylesheet as the online site. The site
%   stylesheet is compiled by Jekyll into docs/_site (not tracked), so the
%   window uses two tracked copies:
%
%       docs/documentation/assets/css/help-light.css   <- just-the-docs-default.css
%       docs/documentation/assets/css/help-dark.css    <- just-the-docs-dark.css
%
%   "default" is the site's own color scheme (color_scheme in _config.yml).
%   Run this after a Jekyll build whenever the theme, the color scheme or
%   docs/_sass changes. The copies differ from the compiled files in two ways:
%       - the icon urls are made relative to the copy's own folder
%         (../icon-plus.png instead of ../../documentation/assets/icon-plus.png),
%         so the help window can find the icons;
%       - a short block of overrides is appended (see below).
%
%   Build first (from docs/):  bundle exec jekyll build
%
%   siteFolder - the Jekyll output folder. Default: docs/_site next to this
%                script's parent folder.

if nargin < 1 || isempty(siteFolder)
    siteFolder = fullfile(fileparts(fileparts(mfilename('fullpath'))), '_site');
end
siteFolder = char(string(siteFolder));
docsFolder = fileparts(fileparts(mfilename('fullpath')));
targetFolder = fullfile(docsFolder, 'documentation', 'assets', 'css');
if ~isfolder(targetFolder)
    mkdir(targetFolder);
end

jobs = {'just-the-docs-default.css', 'help-light.css', iOverrides('light'); ...
        'just-the-docs-dark.css',    'help-dark.css',  iOverrides('dark')};
for k = 1:size(jobs, 1)
    source = fullfile(siteFolder, 'assets', 'css', jobs{k, 1});
    if ~isfile(source)
        error('updateHelpTheme:noBuild', ...
            'Not found: %s. Build the site first (bundle exec jekyll build, in docs/).', source);
    end
    css = fileread(source, 'Encoding', 'UTF-8');
    nUrls = numel(strfind(css, '../../documentation/assets/'));
    css = strrep(css, '../../documentation/assets/', '../');
    output = [css newline newline '/* umIT help window overrides (docs/_scripts/updateHelpTheme.m) */' newline jobs{k, 3}];
    target = fullfile(targetFolder, jobs{k, 2});
    fid = fopen(target, 'w', 'n', 'UTF-8');
    fprintf(fid, '%s', output);
    fclose(fid);
    fprintf('%s -> %s (%.0f KB, %d icon url(s) rewritten)\n', jobs{k, 1}, jobs{k, 2}, numel(output)/1024, nUrls);
end
end

function css = iOverrides(theme)
%IOVERRIDES CSS that adapts the pages' own inline styles to the theme.
%   The function pages carry inline styles written for a light page (the
%   collapsible "optional parameters" bars and their content boxes, equation
%   images drawn as dark text on a transparent background), and the site's
%   custom rules (inline file names <samp>, the info/warning/tip note boxes,
%   code input blocks) use fixed light colors that ignore the color scheme,
%   so light text lands on a light background in the dark scheme.
% Both schemes: the summary box of the function pages (also in
% docs/_sass/custom/custom.scss; repeated here so the copies work without a rebuild).
css = [ ...
    '.fn-summary { margin: 0.75rem 0 1.25rem; padding: 0.25rem 1rem; background-color: rgba(127, 127, 127, 0.10); border-left: 6px solid rgba(127, 127, 127, 0.55); border-radius: 0 4px 4px 0; }' newline ...
    '.fn-summary p { margin: 0.6rem 0; }' newline];
if strcmp(theme, 'dark')
    css = [css ...
        'samp { background-color: #31343f; color: #e6e1e8; }' newline ...
        '.mycollapsible { background-color: #2c2e33; color: #e6e1e8; }' newline ...
        '.active, .mycollapsible:hover { background-color: #3a3d44; }' newline ...
        '.content { background-color: #26282d; color: #e6e1e8; border-color: #44434d; }' newline ...
        '.iconplus, .iconminus { filter: invert(1); }' newline ...
        '.infonote { background-color: #1c2b3a; color: #dbe9f6; }' newline ...
        '.warnnote { background-color: #3a2222; color: #f6dcdc; }' newline ...
        '.tipnote { background-color: #33321a; color: #f3f1cf; }' newline ...
        '.codeinput { background: #31343f; border-color: #44434d; color: #e6e1e8; }' newline ...
        '.highlight, pre.highlight, .highlight pre, .highlight .hll { background: #31343f; color: #e6e1e8; }' newline ...
        'img[src*="_eq" i], img[src*="_Eq"] { filter: invert(1) hue-rotate(180deg); }' newline];
end
end
