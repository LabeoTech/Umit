function theme = pipelineHtmlTheme(figureHandle)
%PIPELINEHTMLTHEME Colours the pipeline HTML panels use to follow the figure's theme.
%
%   THEME = PIPELINEHTMLTHEME(FIGUREHANDLE) returns a struct for the HTML
%   panels of PipelineManagerTool (graph and execution order):
%
%     mode          'light' or 'dark'
%     background    page colour (the figure's own background), '#rrggbb'
%     surface       cards and nodes
%     text          primary text
%     textSecondary secondary text
%     border        outlines
%
%   The mode is the one initializeUmitTheme stored on the figure (the native
%   MATLAB theme from R2025a, the saved umIT preference before). A figure that
%   was never themed counts as light. The colours come from the shared
%   GUIcolorScheme.json, so the panels match the controls around them.
%
%   See also initializeUmitTheme, setGUIcolorScheme.

mode = 'light';
if nargin >= 1 && ~isempty(figureHandle)
    try
        fig = ancestor(figureHandle, 'figure');
        if ~isempty(fig) && isappdata(fig, 'UmitTheme')
            candidate = lower(char(string(getappdata(fig, 'UmitTheme'))));
            if ismember(candidate, {'light', 'dark'})
                mode = candidate;
            end
        end
    catch
        mode = 'light';
    end
end

scheme = jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')), ...
    'GUIcolorScheme.json')));
if strcmp(mode, 'dark')
    palette = scheme.DarkMode;
else
    palette = scheme.LightMode;
end

background = palette.FigureBackground(:).';
text = palette.Foreground(:).';

if strcmp(mode, 'dark')
    % Cards a little lighter than the page, so they stand out without glare.
    surface = background + 0.10 * (text - background);
else
    surface = palette.DataBackground(:).';
end

theme = struct( ...
    'mode', mode, ...
    'background', iHex(background), ...
    'surface', iHex(surface), ...
    'text', iHex(text), ...
    'textSecondary', iHex(0.68 * text + 0.32 * background), ...
    'border', iHex(palette.Border(:).'));
end

function hex = iHex(rgb)
rgb = max(0, min(1, rgb));
hex = sprintf('#%02x%02x%02x', round(255 * rgb));
end
