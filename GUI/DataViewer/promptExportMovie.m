function opts = promptExportMovie(parentFigure, view, options)
%PROMPTEXPORTMOVIE Ask for the File > Export > to mp4 options.
%
%   opts = promptExportMovie(parentFigure, view)
%   opts = promptExportMovie(parentFigure, view, 'Interactive', false, ...
%       'Defaults', struct('Multiplier', 2))
%
%   Modal dialog with: output folder (Browse...) and file name, frame rate
%   multiplier (a dropdown with the items of DataViewer's playback speed
%   dropdown, preset to its current value; the file keeps a fixed frame rate,
%   so a faster speed drops frames and a slower one repeats them, and the
%   length and rendering time are shown live), sliding window size in seconds
%   (or the whole recording), resolution, quality, first and last frame, and
%   whether to include the temporal profile. The crosshair is not an option: the
%   movie follows DataViewer's own show/hide crosshair setting. Returns [] when
%   the user cancels.
%
%   VIEW supplies NumFrames, SourceFrameRate, DefaultFolder (DataViewer's
%   current SaveFolder), DefaultName and PlotAxes (see
%   exportViewerMovieFromView), and optionally SpeedItems and SpeedValue (the
%   items and current value of DataViewer's playback speed dropdown).
%
%   OPTS fields: Folder, FileName, Multiplier, WindowSeconds ([] = whole
%   recording), Resolution [w h], Quality (0-100), FirstFrame, LastFrame,
%   IncludeTraces.
%
%   Name-Value options:
%       Interactive - false: no dialog (tests); the defaults, overridden by
%                     Defaults, are returned. Default true.
%       Defaults    - Struct of option values replacing the built-in defaults.

    arguments
        parentFigure
        view (1, 1) struct
        options.Interactive (1, 1) logical = true
        options.Defaults (1, 1) struct = struct()
    end

cleanupFocus = onCleanup(@() restoreFocusTo(parentFigure));  % return focus to the caller on every exit

    opts = iDefaults(view);
    overrides = fieldnames(options.Defaults);
    for iField = 1:numel(overrides)
        opts.(overrides{iField}) = options.Defaults.(overrides{iField});
    end
    if ~options.Interactive
        return
    end
    opts = iAsk(parentFigure, view, opts);
end

function opts = iDefaults(view)
%IDEFAULTS Built-in option values for a view.

    hasPlot = isfield(view, 'PlotAxes') && ~isempty(view.PlotAxes) && isgraphics(view.PlotAxes);
    multiplier = 1;
    if isfield(view, 'SpeedValue') && ~isempty(view.SpeedValue)
        multiplier = iParseSpeed(view.SpeedValue);     % the viewer's current speed
    end
    opts = struct( ...
        'Folder', char(string(view.DefaultFolder)), ...
        'FileName', char(string(view.DefaultName)), ...
        'Multiplier', multiplier, ...
        'WindowSeconds', 20, ...
        'Resolution', [1920 1080], ...
        'Quality', 75, ...
        'FirstFrame', 1, ...
        'LastFrame', view.NumFrames, ...
        'IncludeTraces', hasPlot);
end

function opts = iAsk(parentFigure, view, defaults)
%IASK Modal options dialog; returns [] on cancel.

    opts = [];
    accepted = false;
    result = defaults;

    rate = view.SourceFrameRate;
    rateKnown = isscalar(rate) && isfinite(rate) && rate > 0;
    if ~rateKnown
        rate = 10;
    end
    hasPlot = isfield(view, 'PlotAxes') && ~isempty(view.PlotAxes) && isgraphics(view.PlotAxes);
    % Same items as DataViewer's playback speed dropdown.
    speedItems = iSpeedItems(view);
    speedFactors = cellfun(@iParseSpeed, speedItems);
    qualityNames = {'Low', 'Medium', 'High'};
    qualityValues = [50 75 95];
    resolutionNames = {'1280 x 720 (720p)', '1920 x 1080 (1080p)'};
    resolutionValues = {[1280 720], [1920 1080]};

    dialog = uifigure('Name', 'Export to mp4', 'WindowStyle', 'modal', ...
        'Position', [100 100 560 426], 'Resize', 'off');
    closeDialog = onCleanup(@() iDeleteIfValid(dialog));
    if ~isempty(parentFigure) && isvalid(parentFigure) && ...
            exist('placeAppInsideCaller', 'file') == 2
        try
            placeAppInsideCaller(parentFigure, dialog, 'center');
        catch
            movegui(dialog, 'center');
        end
    else
        movegui(dialog, 'center');
    end
    try
        initializeUmitTheme(dialog);
    catch
        % Theme is cosmetic.
    end

    % No stretching row: the dialog is exactly as tall as its content (8 control
    % rows, the info text of up to 3 lines, the button row, spacing and padding).
    grid = uigridlayout(dialog, [10 3], ...
        'RowHeight', {30, 30, 30, 30, 30, 30, 30, 30, 58, 34}, ...
        'ColumnWidth', {170, '1x', 110}, 'RowSpacing', 8);

    % Every control gets an explicit row and column: auto-placement would put
    % a control that spans columns on the wrong row.
    iPlace(uilabel(grid, 'Text', 'Save in folder'), 1, 1);
    folderField = iPlace(uieditfield(grid, 'text', 'Value', defaults.Folder), 1, 2);
    iPlace(uibutton(grid, 'Text', 'Browse...', 'ButtonPushedFcn', @(~, ~) iBrowse()), 1, 3);

    iPlace(uilabel(grid, 'Text', 'File name'), 2, 1);
    nameField = iPlace(uieditfield(grid, 'text', 'Value', defaults.FileName), 2, 2);
    iPlace(uilabel(grid, 'Text', '.mp4'), 2, 3);

    iPlace(uilabel(grid, 'Text', 'Frame rate multiplier'), 3, 1);
    multiplierField = iPlace(uidropdown(grid, 'Items', speedItems, ...
        'ItemsData', speedFactors, ...
        'Value', speedFactors(iClosestScalar(speedFactors, defaults.Multiplier)), ...
        'ValueChangedFcn', @(~, ~) iRefreshInfo()), 3, 2);
    multiplierHint = iPlace(uilabel(grid, 'Text', ''), 3, 3);

    iPlace(uilabel(grid, 'Text', 'Sliding window (s)'), 4, 1);
    windowField = iPlace(uieditfield(grid, 'numeric', 'Limits', [0 Inf], ...
        'LowerLimitInclusive', 'off'), 4, 2);
    if isempty(defaults.WindowSeconds)
        windowField.Value = 20;
    else
        windowField.Value = defaults.WindowSeconds;
    end
    fullBox = iPlace(uicheckbox(grid, 'Text', 'Whole recording', ...
        'Value', isempty(defaults.WindowSeconds), ...
        'ValueChangedFcn', @(~, ~) iSyncWindow()), 4, 3);

    iPlace(uilabel(grid, 'Text', 'Resolution'), 5, 1);
    resolutionDrop = iPlace(uidropdown(grid, 'Items', resolutionNames, 'ItemsData', 1:2, ...
        'Value', iClosestIndex(resolutionValues, defaults.Resolution)), 5, [2 3]);

    iPlace(uilabel(grid, 'Text', 'Quality'), 6, 1);
    qualityDrop = iPlace(uidropdown(grid, 'Items', qualityNames, 'ItemsData', 1:3, ...
        'Value', iClosestScalar(qualityValues, defaults.Quality)), 6, [2 3]);

    iPlace(uilabel(grid, 'Text', 'Frames (first - last)'), 7, 1);
    framesGrid = iPlace(uigridlayout(grid, [1 3], 'ColumnWidth', {'1x', 20, '1x'}, ...
        'Padding', [0 0 0 0], 'ColumnSpacing', 6), 7, [2 3]);
    firstField = uieditfield(framesGrid, 'numeric', 'Value', defaults.FirstFrame, ...
        'Limits', [1 view.NumFrames], 'RoundFractionalValues', 'on', ...
        'ValueChangedFcn', @(~, ~) iRefreshInfo());
    uilabel(framesGrid, 'Text', '-', 'HorizontalAlignment', 'center');
    lastField = uieditfield(framesGrid, 'numeric', 'Value', defaults.LastFrame, ...
        'Limits', [1 view.NumFrames], 'RoundFractionalValues', 'on', ...
        'ValueChangedFcn', @(~, ~) iRefreshInfo());

    tracesBox = iPlace(uicheckbox(grid, 'Text', 'Include the temporal profile', ...
        'Value', defaults.IncludeTraces && hasPlot, 'Enable', hasPlot), 8, [1 3]);
    infoLabel = iPlace(uilabel(grid, 'Text', '', 'WordWrap', 'on', ...
        'VerticalAlignment', 'top'), 9, [1 3]);

    buttons = iPlace(uigridlayout(grid, [1 3], 'ColumnWidth', {'1x', 110, 110}, ...
        'Padding', [0 0 0 0]), 10, [1 3]);
    uilabel(buttons, 'Text', '');
    uibutton(buttons, 'Text', 'Export', 'ButtonPushedFcn', @(~, ~) iAccept());
    uibutton(buttons, 'Text', 'Cancel', 'ButtonPushedFcn', @(~, ~) iClose());
    dialog.CloseRequestFcn = @(~, ~) iClose();

    iSyncWindow();
    iRefreshInfo();
    uiwait(dialog);
    % Delete now: the nested callbacks keep this workspace alive, and a
    % lingering modal dialog would hide the caller's next dialog.
    iDeleteIfValid(dialog);
    if accepted
        opts = result;
    end

    function iBrowse()
        start = folderField.Value;
        if ~isfolder(start)
            start = pwd;
        end
        picked = uigetdir(start, 'Select folder for the movie');
        figure(dialog);
        if ~isequal(picked, 0)
            folderField.Value = picked;
        end
    end

    function iSyncWindow()
        windowField.Enable = ~fullBox.Value;
    end

    function iRefreshInfo()
        nSelected = max(1, lastField.Value - firstField.Value + 1);
        % The file keeps a fixed frame rate: a faster speed drops frames, a
        % slower one repeats them (planViewerMovieFrames, as DataViewer plays).
        plan = planViewerMovieFrames(nSelected, rate, multiplierField.Value);
        if plan.TargetRate > plan.OutputFrameRate * (1 + 1e-9)
            multiplierHint.Text = 'drops frames';
        elseif plan.TargetRate < plan.OutputFrameRate * (1 - 1e-9)
            multiplierHint.Text = 'repeats frames';
        else
            multiplierHint.Text = 'every frame';
        end
        if rateKnown
            rateText = sprintf('Data rate %.3g Hz.', rate);
        else
            rateText = 'The data have no frame rate: playback is based on 10 fps.';
        end
        infoLabel.Text = sprintf(['%s The file is %g fps, with a "Movie speed: %gx" ' ...
            'tag. %d selected frames give %d movie frames (about %s). Rendering takes ' ...
            'about %s (%d distinct frames, roughly 0.2 s each).'], ...
            rateText, plan.OutputFrameRate, multiplierField.Value, nSelected, ...
            plan.NumOutput, iDuration(plan.DurationSeconds), ...
            iDuration(0.2 * plan.NumRendered), plan.NumRendered);
    end

    function iAccept()
        folder = strtrim(folderField.Value);
        name = strtrim(nameField.Value);
        if ~isfolder(folder)
            uialert(dialog, sprintf('The folder does not exist:\n%s', folder), ...
                'Export to mp4', 'Icon', 'warning');
            return
        end
        if isempty(name) || ~isempty(regexp(name, '[\\/:*?"<>|]', 'once'))
            uialert(dialog, 'Enter a file name without \ / : * ? " < > |.', ...
                'Export to mp4', 'Icon', 'warning');
            return
        end
        if lastField.Value < firstField.Value
            uialert(dialog, 'The last frame must not be before the first frame.', ...
                'Export to mp4', 'Icon', 'warning');
            return
        end
        result = struct( ...
            'Folder', folder, ...
            'FileName', name, ...
            'Multiplier', multiplierField.Value, ...
            'WindowSeconds', iWindowValue(), ...
            'Resolution', resolutionValues{resolutionDrop.Value}, ...
            'Quality', qualityValues(qualityDrop.Value), ...
            'FirstFrame', firstField.Value, ...
            'LastFrame', lastField.Value, ...
            'IncludeTraces', logical(tracesBox.Value));
        accepted = true;
        uiresume(dialog);
    end

    function value = iWindowValue()
        if fullBox.Value
            value = [];
        else
            value = windowField.Value;
        end
    end

    function iClose()
        accepted = false;
        uiresume(dialog);
    end
end

function items = iSpeedItems(view)
%ISPEEDITEMS Speed items of the viewer's dropdown, or its standard list.

    items = {'0.25x', '0.5x', '1x', '2x', '4x'};
    if isfield(view, 'SpeedItems') && ~isempty(view.SpeedItems)
        items = cellstr(string(view.SpeedItems));
    end
end

function factor = iParseSpeed(text)
%IPARSESPEED Speed factor of a dropdown item such as '0.5x' (1 if unreadable).
%
%   Same parsing as DataViewer's getMovieSpeedFactor.

    factor = 1;
    tok = regexp(char(string(text)), '([0-9]*\.?[0-9]+)', 'tokens', 'once');
    if isempty(tok)
        return
    end
    parsed = str2double(tok{1});
    if isfinite(parsed) && parsed > 0
        factor = parsed;
    end
end

function handle = iPlace(handle, row, column)
%IPLACE Put a control in an explicit grid cell and return it.

    handle.Layout.Row = row;
    handle.Layout.Column = column;
end

function index = iClosestIndex(values, target)
%ICLOSESTINDEX Index of the resolution preset closest to target.

    distances = cellfun(@(v) norm(double(v) - double(target(:).')), values);
    [~, index] = min(distances);
end

function index = iClosestScalar(values, target)
%ICLOSESTSCALAR Index of the quality preset closest to target.

    [~, index] = min(abs(values - target));
end

function text = iDuration(seconds)
%IDURATION Short human-readable duration.

    if seconds < 90
        text = sprintf('%d s', max(1, round(seconds)));
    elseif seconds < 5400
        text = sprintf('%d min', round(seconds / 60));
    else
        text = sprintf('%.1f h', seconds / 3600);
    end
end

function iDeleteIfValid(handle)
%IDELETEIFVALID Delete a graphics handle that may already be gone.

    if isvalid(handle)
        delete(handle);
    end
end
