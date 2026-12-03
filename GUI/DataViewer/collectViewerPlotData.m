function data = collectViewerPlotData(plotAxes, options)
%COLLECTVIEWERPLOTDATA Read the visible traces and event bands of a plot axes.
%
%   data = collectViewerPlotData(plotAxes)
%   data = collectViewerPlotData(plotAxes, 'Exclude', handles, ...
%       'EventPatches', patchHandles, 'Labels', {handle, 'label'; ...})
%
%   Returns what DataViewer's temporal profile shows right now, so a movie
%   export matches the screen without re-deriving the traces: every visible
%   line with more than two points (the two-point current-time bar is never a
%   trace), including lines hidden from Children by HandleVisibility 'off'
%   (the crosshair trace and the ROI traces), and the extents of the event
%   patches.
%
%   Name-Value options:
%       Exclude      - Graphics handles to skip (for example the time bar).
%       EventPatches - Patch handles that are event bands; their x extent
%                      becomes an event window. Other patches (SEM bands) are
%                      ignored.
%       Labels       - Nx2 cell, {handle, label}: legend text for a line whose
%                      DisplayName is empty or not wanted (for example the
%                      crosshair trace).
%
%   Output fields:
%       Traces       - [nTrace x nTime] double, on the time vector of the first
%                      trace (other traces of another length are interpolated
%                      onto it, NaN outside their range).
%       TraceTime    - [1 x nTime] double.
%       TraceNames   - 1 x nTrace cellstr (label, DisplayName, or "Trace k").
%       TraceColors  - [nTrace x 3] double.
%       EventWindows - [nEvent x 2] [start stop] in x units.
%       EventLabel   - DisplayName of the first event patch ('' when none).
%
%   Everything is empty when the axes show no trace.

    arguments
        plotAxes (1, 1) matlab.graphics.axis.Axes
        options.Exclude = gobjects(0)
        options.EventPatches = gobjects(0)
        options.Labels cell = {}
    end

    data = struct('Traces', zeros(0, 0), 'TraceTime', zeros(1, 0), ...
        'TraceNames', {cell(1, 0)}, 'TraceColors', zeros(0, 3), ...
        'EventWindows', zeros(0, 2), 'EventLabel', '');

    exclude = options.Exclude;
    if ~isempty(exclude)
        exclude = exclude(isgraphics(exclude));
    end

    % allchild, not Children: DataViewer creates its trace lines with
    % HandleVisibility 'off', which Children leaves out. The list is front to
    % back; flip it to the drawing order so the legend matches the viewer.
    children = flip(allchild(plotAxes));
    lines = gobjects(0);
    for iChild = 1:numel(children)
        h = children(iChild);
        % Type is 'line' for both plot() lines and line() primitives.
        if ~isgraphics(h, 'line') || ~strcmp(h.Visible, 'on')
            continue
        end
        if numel(h.XData) <= 2 || any(h == exclude)
            continue
        end
        lines(end + 1) = h; %#ok<AGROW>
    end

    if ~isempty(lines)
        traceTime = double(lines(1).XData(:).');
        nTrace = numel(lines);
        traces = nan(nTrace, numel(traceTime));
        names = cell(1, nTrace);
        colors = zeros(nTrace, 3);
        for iTrace = 1:nTrace
            h = lines(iTrace);
            x = double(h.XData(:).');
            y = double(h.YData(:).');
            if isequal(x, traceTime)
                traces(iTrace, :) = y;
            else
                [xUnique, iu] = unique(x, 'stable');
                traces(iTrace, :) = interp1(xUnique, y(iu), traceTime, 'linear', NaN);
            end
            names{iTrace} = iLabel(h, options.Labels, iTrace);
            c = h.Color;
            if ischar(c) || isstring(c)
                c = validatecolor(c);
            end
            colors(iTrace, :) = double(c(1:3));
        end
        data.Traces = traces;
        data.TraceTime = traceTime;
        data.TraceNames = names;
        data.TraceColors = colors;
    end

    patches = options.EventPatches;
    if ~isempty(patches)
        patches = patches(isgraphics(patches));
    end
    windows = zeros(0, 2);
    for iPatch = 1:numel(patches)
        h = patches(iPatch);
        if ~strcmp(h.Visible, 'on') || isempty(h.XData)
            continue
        end
        x = double(h.XData(:));
        windows(end + 1, :) = [min(x), max(x)]; %#ok<AGROW>
        if isempty(data.EventLabel) && ~isempty(h.DisplayName)
            data.EventLabel = h.DisplayName;
        end
    end
    data.EventWindows = windows;
end

function label = iLabel(lineHandle, labels, index)
%ILABEL Legend text of one line.

    label = '';
    for iRow = 1:size(labels, 1)
        if isequal(labels{iRow, 1}, lineHandle)
            label = char(string(labels{iRow, 2}));
            break
        end
    end
    if isempty(label)
        label = char(string(lineHandle.DisplayName));
    end
    if isempty(label)
        label = sprintf('Trace %d', index);
    end
end
