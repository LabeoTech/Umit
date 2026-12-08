function position = fitFigureToScreen(figureHandle, options)
%FITFIGURETOSCREEN Keep a window fully on its monitor, shrinking it if needed.
%
%   position = fitFigureToScreen(figureHandle)
%   position = fitFigureToScreen(figureHandle, 'MinimumSize', [640 480])
%
%   Apps are designed at a fixed size such as [100 100 1300 944] pixels. On a
%   smaller or scaled screen (for example 1920x1200 at 125%, which MATLAB sees
%   as 1536x960) such a window opens with its title bar above the screen, where
%   it cannot be dragged. This function fits the window inside the monitor
%   that holds its centre:
%       - a resizable window (Resize on) is shrunk until it fits, one
%         dimension at a time, never below MinimumSize; the app layouts
%         reflow. A window that already fits keeps its size.
%       - a non-resizable window keeps its size and is only moved.
%       - the window is then moved so that its title bar, menu bar and bottom
%         edge are on the monitor and clear of the taskbar.
%   Maximized and full-screen windows are left alone.
%
%   MATLAB does not report the taskbar or window frame, so they are
%   allowances in pixels (name-value options below). Positions are MATLAB
%   figure positions (pixels, origin at the bottom left of the primary screen).
%
%   Name-Value options:
%       Monitors          - [left bottom width height] rows, in MATLAB figure
%                           coordinates. Default get(groot, 'MonitorPositions').
%       TaskbarAllowance  - Space kept free at the bottom. Default 48.
%       TitleBarAllowance - Title bar plus top frame. Default 40.
%       MenuBarAllowance  - Extra top space when the window has a menu bar.
%                           Default 22.
%       EdgeMargin        - Free space at the bottom and sides. Default 8.
%       MinimumSize       - Smallest [width height] a shrink may produce.
%                           Default [640 480].
%
%   Returns the final figure position.
%
%   See also placeAppInsideCaller, movegui.

arguments
    figureHandle (1, 1) matlab.ui.Figure
    options.Monitors (:, 4) double = zeros(0, 4)
    options.TaskbarAllowance (1, 1) double = 48
    options.TitleBarAllowance (1, 1) double = 40
    options.MenuBarAllowance (1, 1) double = 22
    options.EdgeMargin (1, 1) double = 8
    options.MinimumSize (1, 2) double = [640 480]
end

position = figureHandle.Position;

windowState = '';
if isprop(figureHandle, 'WindowState')
    windowState = char(string(figureHandle.WindowState));
end
if ismember(windowState, {'maximized', 'fullscreen'})
    return
end

monitors = options.Monitors;
if isempty(monitors)
    monitors = get(groot, 'MonitorPositions');
end
if isempty(monitors)
    return
end

monitor = iMonitorOf(position, monitors);

hasMenuBar = any(arrayfun(@(child) isa(child, 'matlab.ui.container.Menu'), ...
    figureHandle.Children));
topAllowance = options.TitleBarAllowance + ...
    double(hasMenuBar) * options.MenuBarAllowance;

usableLeft = monitor(1);
usableRight = monitor(1) + monitor(3);
usableBottom = monitor(2) + options.TaskbarAllowance + options.EdgeMargin;
usableTop = monitor(2) + monitor(4) - topAllowance;
usableWidth = usableRight - usableLeft - 2 * options.EdgeMargin;
usableHeight = usableTop - usableBottom;

width = position(3);
height = position(4);
if strcmp(char(string(figureHandle.Resize)), 'on')
    width = iShrink(width, usableWidth, options.MinimumSize(1));
    height = iShrink(height, usableHeight, options.MinimumSize(2));
end

left = min(max(position(1), usableLeft + options.EdgeMargin), ...
    usableRight - options.EdgeMargin - width);
bottom = min(max(position(2), usableBottom), usableTop - height);

newPosition = [left bottom width height];
if ~isequal(newPosition, position)
    figureHandle.Position = newPosition;
end
position = figureHandle.Position;

end

function value = iShrink(value, available, minimum)
% Shrink VALUE to AVAILABLE, but not below MINIMUM (a window that is already
% smaller than MINIMUM is not enlarged).
if value > available
    value = max(available, min(minimum, value));
end
end

function monitor = iMonitorOf(position, monitors)
% Monitor holding the window centre, else the one with the nearest centre.
centre = [position(1) + position(3) / 2, position(2) + position(4) / 2];
inside = centre(1) >= monitors(:, 1) & ...
    centre(1) <= monitors(:, 1) + monitors(:, 3) & ...
    centre(2) >= monitors(:, 2) & ...
    centre(2) <= monitors(:, 2) + monitors(:, 4);
if any(inside)
    monitor = monitors(find(inside, 1), :);
    return
end
monitorCentres = [monitors(:, 1) + monitors(:, 3) / 2, ...
    monitors(:, 2) + monitors(:, 4) / 2];
[~, nearest] = min(hypot(monitorCentres(:, 1) - centre(1), ...
    monitorCentres(:, 2) - centre(2)));
monitor = monitors(nearest, :);
end
