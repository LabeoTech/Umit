function mode = getNativeThemeMode(options)
%GETNATIVETHEMEMODE Native MATLAB figure theme ("light"/"dark"), or '' if none.
%
%   mode = getNativeThemeMode()
%   mode = getNativeThemeMode('Figure', visibleFigure)
%   mode = getNativeThemeMode('Refresh', true)
%   getNativeThemeMode('Override', value)
%
%   From R2025a, MATLAB figures follow a native light/dark theme (the MATLAB
%   or operating-system theme). On those releases umIT follows that theme
%   instead of its own preference. Earlier releases have no native theme: the
%   Theme property of a figure is only an empty placeholder, and this function
%   returns '' so the umIT preference applies.
%
%   Support is detected from the figure itself (a real GraphicsTheme object),
%   not from the release number.
%
%   A hidden figure reports "light" until it is shown, so the mode must be
%   read from a figure that has been displayed. The result is cached for the
%   MATLAB session:
%       - 'Figure': read (and cache) the mode of an already visible figure.
%         DataViewerSplash does this at start-up, at no extra cost.
%       - Without a cached value, a tiny figure is shown for an instant, read
%         and deleted.
%       - 'Refresh': discard the cache and read again.
%
%   'Override' is a test seam and takes "none" (pretend there is no native
%   theme), "light" or "dark" (pretend that native theme), or "clear".
%
%   See also initializeUmitTheme, DataViewerPreferences, DataViewerSplash.

arguments
    options.Figure = []
    options.Refresh (1, 1) logical = false
    options.Override (1, 1) string = ""
end

persistent cachedMode isResolved overrideMode
if isempty(isResolved)
    isResolved = false;
    cachedMode = '';
    overrideMode = "";
end

if options.Override ~= ""
    if ~ismember(options.Override, ["none", "light", "dark", "clear"])
        error('Umitoolbox:getNativeThemeMode:InvalidOverride', ...
            'Override must be "none", "light", "dark" or "clear".');
    end
    if options.Override == "clear"
        overrideMode = "";
    else
        overrideMode = options.Override;
    end
end

if overrideMode ~= ""
    if overrideMode == "none"
        mode = '';
    else
        mode = char(overrideMode);
    end
    return
end

if options.Refresh
    isResolved = false;
end

if ~isempty(options.Figure) && isscalar(options.Figure) && ...
        isgraphics(options.Figure)
    cachedMode = iReadMode(options.Figure);
    isResolved = true;
elseif ~isResolved
    cachedMode = iProbeMode();
    isResolved = true;
end

mode = cachedMode;

end

function mode = iReadMode(figureHandle)
mode = '';
try
    if ~isprop(figureHandle, 'Theme') || ...
            ~isa(figureHandle.Theme, 'matlab.graphics.theme.GraphicsTheme')
        return
    end
    value = lower(char(string(figureHandle.Theme.BaseColorStyle)));
    if ismember(value, {'light', 'dark'})
        mode = value;
    end
catch
    mode = '';
end
end

function mode = iProbeMode()
mode = '';
probe = [];
try
    probe = figure('Visible', 'off', ...
        'HandleVisibility', 'off', ...
        'IntegerHandle', 'off', ...
        'NumberTitle', 'off', ...
        'MenuBar', 'none', ...
        'ToolBar', 'none', ...
        'Position', [20 20 40 40]);
    if ~isprop(probe, 'Theme') || ...
            ~isa(probe.Theme, 'matlab.graphics.theme.GraphicsTheme')
        delete(probe);
        return
    end
    % Native themes exist but could not be read: fall back to light.
    mode = 'light';
    probe.Visible = 'on';
    drawnow
    detected = iReadMode(probe);
    if ~isempty(detected)
        mode = detected;
    end
catch
    % Keep what was determined so far.
end
if ~isempty(probe) && isvalid(probe)
    delete(probe);
end
end
