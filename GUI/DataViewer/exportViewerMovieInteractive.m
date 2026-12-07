function result = exportViewerMovieInteractive(view, parentFigure, options)
%EXPORTVIEWERMOVIEINTERACTIVE File > Export > to mp4: dialog, progress, report.
%
%   result = exportViewerMovieInteractive(view, parentFigure)
%   result = exportViewerMovieInteractive(view, parentFigure, ...
%       'Interactive', false, 'Options', opts)
%
%   Asks for the options (promptExportMovie), asks before replacing an
%   existing file, renders with exportViewerMovieFromView under a progress
%   dialog with a Cancel button, and reports the outcome in a dialog with an
%   "Open folder" button (the movie is selected in the file browser).
%   Errors are reported, never rethrown, so the DataViewer callback stays
%   thin. A cancelled export keeps the partial file.
%
%   RESULT fields: Success, Cancelled, File, Message (for the status line)
%   and Severity ('info', 'warning' or 'error').
%
%   Name-Value options:
%       Interactive - false: no dialog, confirmation, progress or alert (tests);
%                     Options must then hold the option struct. Default true.
%       Options     - Option struct used when Interactive is false.

    arguments
        view (1, 1) struct
        parentFigure
        options.Interactive (1, 1) logical = true
        options.Options struct = struct()
    end

cleanupFocus = onCleanup(@() restoreFocusTo(parentFigure));  % return focus to the caller on every exit

    result = struct('Success', false, 'Cancelled', false, 'File', '', ...
        'Message', '', 'Severity', 'info');

    if options.Interactive
        opts = promptExportMovie(parentFigure, view);
        if isempty(opts)
            result.Cancelled = true;
            result.Message = 'Movie export cancelled.';
            return
        end
    else
        opts = options.Options;
    end

    [~, baseName, ext] = fileparts(char(string(opts.FileName)));
    if strcmpi(ext, '.mp4')
        fileName = [baseName '.mp4'];
    else
        fileName = [baseName ext '.mp4'];
    end
    targetFile = fullfile(opts.Folder, fileName);

    if options.Interactive && isfile(targetFile)
        choice = uiconfirm(parentFigure, ...
            sprintf('The file already exists:\n%s\n\nReplace it?', targetFile), ...
            'Export to mp4', 'Options', {'Replace', 'Cancel'}, ...
            'DefaultOption', 'Cancel', 'CancelOption', 'Cancel', 'Icon', 'warning');
        if ~strcmp(choice, 'Replace')
            result.Cancelled = true;
            result.Message = 'Movie export cancelled.';
            return
        end
    end

    progress = [];
    progressFcn = [];
    if options.Interactive
        progress = uiprogressdlg(parentFigure, 'Title', 'Exporting movie', ...
            'Message', 'Rendering frames...', 'Cancelable', 'on', 'Value', 0);
        progressFcn = @(fraction) iUpdateProgress(progress, fraction);
    end
    cleanupProgress = onCleanup(@() iCloseProgress(progress));

    try
        exportResult = exportViewerMovieFromView(view, opts, progressFcn);
        result.File = exportResult.File;
        if exportResult.Cancelled
            result.Cancelled = true;
            result.Severity = 'warning';
            result.Message = sprintf(['Movie export cancelled after %d of %d frames; the ' ...
                'partial file was kept: %s'], exportResult.FramesWritten, ...
                exportResult.FramesRequested, exportResult.File);
        else
            result.Success = true;
            result.Message = sprintf('Movie export completed (%d frames): %s', ...
                exportResult.FramesWritten, exportResult.File);
        end
    catch ME
        result.Severity = 'error';
        result.Message = sprintf('Movie export failed: %s', ME.message);
    end

    iCloseProgress(progress);
    if options.Interactive
        iReport(parentFigure, result);
    end
end

function cancel = iUpdateProgress(progress, fraction)
%IUPDATEPROGRESS Advance the progress dialog; true when the user cancelled.

    cancel = false;
    if isempty(progress) || ~isvalid(progress)
        return
    end
    if progress.CancelRequested
        cancel = true;
        return
    end
    progress.Value = min(max(fraction, 0), 1);
    progress.Message = sprintf('Rendering frames... %d%%', round(100 * fraction));
    drawnow limitrate
end

function iCloseProgress(progress)
%ICLOSEPROGRESS Close the progress dialog if it is still open.

    if ~isempty(progress) && isvalid(progress)
        close(progress);
    end
end

function iReport(parentFigure, result)
%IREPORT Show the outcome; offer to open the folder when there is a movie file.
%
%   A completed or cancelled export has a file, so its dialog has an
%   "Open folder" button next to "Close". A failure is a plain alert.

    switch result.Severity
        case 'error'
            icon = 'error';
            title = 'Export to mp4 failed';
        case 'warning'
            icon = 'warning';
            title = 'Export to mp4 cancelled';
        otherwise
            icon = 'success';
            title = 'Export to mp4 completed';
    end
    hasFile = ~isempty(result.File) && isfile(result.File);
    try
        if hasFile && ~strcmp(result.Severity, 'error')
            choice = uiconfirm(parentFigure, result.Message, title, ...
                'Options', {'Open folder', 'Close'}, ...
                'DefaultOption', 'Open folder', 'CancelOption', 'Close', ...
                'Icon', icon);
            if strcmp(choice, 'Open folder')
                iOpenFolder(result.File);
            end
        else
            uialert(parentFigure, result.Message, title, 'Icon', icon);
        end
    catch
        fprintf('[DataViewer] %s: %s\n', title, result.Message);
    end
end

function iOpenFolder(file)
%IOPENFOLDER Show the movie in the system file browser (selected where possible).

    try
        if ispc
            % explorer reports exit status 1 even when it works.
            system(sprintf('explorer /select,"%s"', strrep(file, '/', '\')));
        elseif ismac
            system(sprintf('open -R "%s"', file));
        else
            system(sprintf('xdg-open "%s" &', fileparts(file)));
        end
    catch
        % Opening the folder is a convenience; a failure is not an export error.
    end
end
