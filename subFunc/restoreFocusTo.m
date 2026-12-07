function restoreFocusTo(target)
%RESTOREFOCUSTO Return keyboard focus to a UMIT window after a dialog, picker or tool.
%
%   restoreFocusTo(TARGET)
%
%   Native file/folder pickers, modal dialogs and child tools leave the keyboard
%   focus on a stale control (or on another window), so shortcuts handled by the
%   caller's WindowKeyPressFcn stop working until the user clicks the window.
%   Call this right after the operation, on every exit path.
%
%   TARGET may be a figure/uifigure handle, an App Designer app object with a
%   UIFigure property, or empty. It never throws: an empty, deleted, hidden or
%   non-figure target is silently ignored, so it is safe in cleanup code and in
%   headless tests.
%
%   Example:
%       folder = uigetdir(startFolder, 'Select folder');
%       restoreFocusTo(app.UIFigure);
%
%   See also focus, figure, placeAppInsideCaller.

if nargin < 1 || isempty(target)
    return
end

fig = [];
try
    fig = target;
    if ~isa(fig, 'matlab.ui.Figure')
        if isobject(fig) && isscalar(fig) && isvalid(fig) && isprop(fig, 'UIFigure')
            fig = fig.UIFigure;
        else
            return
        end
    end

    if isempty(fig) || ~isscalar(fig) || ~isvalid(fig) || ~strcmp(fig.Visible, 'on')
        return
    end

    drawnow;
    focus(fig);
catch
    try
        if isa(fig, 'matlab.ui.Figure') && isscalar(fig) && isvalid(fig) ...
                && strcmp(fig.Visible, 'on')
            figure(fig);
        end
    catch
    end
end
end
