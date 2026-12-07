function cb = syncImageColorbar(ax, cb, show, varargin)
%SYNCIMAGECOLORBAR Show, refresh or remove the colorbar of the DataViewer image axes.
%
%   cb = syncImageColorbar(ax, cb, show)
%   cb = syncImageColorbar(ax, cb, show, 'Label', text)
%
%   The colorbar is the native MATLAB colorbar of the image axes, placed at
%   the right of the axes (east outside). MATLAB links it to the axes, so its
%   limits are always the axes CLim (data units, never the Clip slider units)
%   and its colors are always the axes Colormap, including an inverted map.
%   Clip, Auto, Set Limits, colormap, Invert, source and event-mode changes
%   therefore need no call to this function. Call it only to show or hide
%   the colorbar and after a theme change.
%
%   Hiding deletes the colorbar. Setting Visible to 'off' would keep the
%   space the colorbar took from the axes, so the previous layout would not
%   come back.
%
%   Inputs:
%       ax    - Image axes (uiaxes or axes).
%       cb    - Current colorbar handle, or [] / gobjects(0) when none.
%       show  - True to show (create when missing and refresh), false to remove.
%
%   Name-Value options:
%       Label - Text beside the colorbar (for example the unit of the
%               displayed data). Default: leave the current label unchanged
%               (empty for a new colorbar).
%
%   Output:
%       cb - Valid colorbar handle when shown, gobjects(0) when hidden.
%
%   The tick and box color follow the axes ruler color, so a light/dark theme
%   change only needs this function to be called again.

    p = inputParser;
    p.FunctionName = 'syncImageColorbar';
    addRequired(p, 'ax', @(x) isscalar(x) && isgraphics(x, 'axes'));
    % A deleted (stale) handle is accepted; it is replaced when show is true.
    addRequired(p, 'cb', @(x) isempty(x) || isscalar(x));
    addRequired(p, 'show', @(x) (islogical(x) || isnumeric(x)) && isscalar(x));
    addParameter(p, 'Label', [], @(x) isempty(x) || ischar(x) || ...
        (isstring(x) && isscalar(x)));
    parse(p, ax, cb, show, varargin{:});
    label = p.Results.Label;

    hasColorbar = ~isempty(cb) && isgraphics(cb, 'colorbar');

    if ~show
        if hasColorbar
            delete(cb);
        end
        cb = gobjects(0);
        return
    end

    if ~hasColorbar
        cb = colorbar(ax, 'eastoutside');
        cb.TickDirection = 'out';
        cb.Box = 'on';
        cb.Label.Interpreter = 'none';
    end

    % Follow the theme: ticks, box and label use the axes ruler color.
    % Skip the set when unchanged: each assignment triggers a colorbar update.
    if ~isequal(cb.Color, ax.XColor)
        cb.Color = ax.XColor;
    end

    if ~isempty(label)
        cb.Label.String = char(label);
    end
end
