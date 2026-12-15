function updateProgressDialog(dlg, fraction, message)
%UPDATEPROGRESSDIALOG Update a uiprogressdlg from inside a blocking call.
%
%   updateProgressDialog(dlg, fraction, message)
%
%   Sets the dialog's Value and Message and flushes the graphics queue
%   (drawnow limitrate), so the dialog repaints while the caller is busy
%   reading. Does nothing when the dialog was already closed. Intended as
%   the target of a progress callback, for example the progressFcn option
%   of DatImageSource:
%
%       dlg = uiprogressdlg(app.UIFigure, 'Title', 'Opening data');
%       src = DatImageSource(file, 'progressFcn', ...
%           @(f, m) updateProgressDialog(dlg, f, m));

if isempty(dlg) || ~isvalid(dlg)
    return
end

dlg.Value = min(max(double(fraction), 0), 1);
dlg.Message = char(string(message));
drawnow limitrate
end
