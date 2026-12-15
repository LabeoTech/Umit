function fig = pipelineRunSummaryWindow(result, options)
%PIPELINERUNSUMMARYWINDOW The Pipeline Summary window of PipelineManagerTool.
%
%   FIG = PIPELINERUNSUMMARYWINDOW(RESULT) shows how a run went, reduced to
%   what matters: the outcome, which folders ran, their warnings and errors
%   (short message, full message, copy), the steps run or reused in each
%   folder, and the files created. Export report... writes the same, in full,
%   to one text file for troubleshooting.
%
%   Name-value arguments:
%     Parent    figure the window opens over (centred on it)
%     CloseFcn  function called without arguments when the window is closed
%               (default: the window is deleted)
%     Visible   'on' (default) or 'off', for tests
%     Modal     true (default) for a modal window
%
%   The figure's UserData holds the report (field Report) and the handles a
%   test can drive.
%
%   See also PipelineRunReport.

arguments
    result = []
    options.Parent = []
    options.CloseFcn = []
    options.Visible (1, :) char = 'on'
    options.Modal (1, 1) logical = true
end

report = PipelineRunReport.fromResult(result);
folders = report.folders;
isIssue = iIssueMask(folders);

figW = 1120;
figH = 660;
position = [100 100 figW figH];
if ~isempty(options.Parent) && isgraphics(options.Parent)
    parentPosition = options.Parent.Position;
    position(1) = parentPosition(1) + max(20, (parentPosition(3) - figW) / 2);
    position(2) = parentPosition(2) + max(20, (parentPosition(4) - figH) / 2);
end

fig = uifigure('Name', 'Pipeline Summary', 'Position', position, ...
    'Resize', 'on', 'Visible', options.Visible);
if options.Modal
    fig.WindowStyle = 'modal';
end
closeWindow = @() iClose(fig, options.CloseFcn);
fig.CloseRequestFcn = @(~, ~) closeWindow();

main = uigridlayout(fig, [2 1]);
main.RowHeight = {62, '1x'};
main.Padding = [10 10 10 10];
main.RowSpacing = 8;

% ---- banner -------------------------------------------------------------------------
banner = uigridlayout(main, [2 3]);
banner.Layout.Row = 1;
banner.RowHeight = {26, 22};
banner.ColumnWidth = {'1x', 150, 90};
banner.Padding = [0 0 0 0];
banner.ColumnSpacing = 8;
banner.RowSpacing = 2;

titleLabel = uilabel(banner);
titleLabel.Layout.Row = 1;
titleLabel.Layout.Column = 1;
titleLabel.FontSize = 16;
titleLabel.FontWeight = 'bold';
titleLabel.Text = ['Run summary: ' report.outcomeText];

headlineLabel = uilabel(banner);
headlineLabel.Layout.Row = 2;
headlineLabel.Layout.Column = 1;
headlineText = char(report.headline);
if report.durationText ~= ""
    headlineText = [headlineText '  Duration: ' char(report.durationText) '.'];
end
headlineLabel.Text = headlineText;

exportButton = uibutton(banner, 'push');
exportButton.Layout.Row = [1 2];
exportButton.Layout.Column = 2;
exportButton.Text = 'Export report...';
exportButton.Tooltip = 'Save the full report (every message in full) as one text file for troubleshooting.';
exportButton.ButtonPushedFcn = @(~, ~) exportReport();

closeButton = uibutton(banner, 'push');
closeButton.Layout.Row = [1 2];
closeButton.Layout.Column = 3;
closeButton.Text = 'Close';
closeButton.ButtonPushedFcn = @(~, ~) closeWindow();

% ---- body: folders on the left, the selected folder on the right ------------------------
body = uigridlayout(main, [1 2]);
body.Layout.Row = 2;
body.ColumnWidth = {'1.15x', '1x'};
body.Padding = [0 0 0 0];
body.ColumnSpacing = 10;

left = uipanel(body, 'Title', 'Folders');
left.Layout.Column = 1;
leftGrid = uigridlayout(left, [2 1]);
leftGrid.RowHeight = {22, '1x'};
leftGrid.Padding = [8 6 8 8];
leftGrid.RowSpacing = 6;

onlyIssues = uicheckbox(leftGrid);
onlyIssues.Layout.Row = 1;
onlyIssues.Text = 'Only folders with issues';
onlyIssues.Value = false;
onlyIssues.Enable = onOff(any(isIssue) && any(~isIssue));
onlyIssues.ValueChangedFcn = @(~, ~) fillFolders();

folderTable = uitable(leftGrid);
folderTable.Layout.Row = 2;
folderTable.RowName = {};
folderTable.ColumnName = {'Folder', 'Status', 'Steps', 'Files', 'Issues'};
folderTable.ColumnWidth = {'auto', 96, 112, 42, 124};
folderTable.ColumnEditable = false;
folderTable.SelectionType = 'row';
folderTable.Multiselect = 'off';
folderTable.CellSelectionCallback = @(~, event) onFolderSelected(event);

right = uipanel(body, 'Title', 'Selected folder');
right.Layout.Column = 2;
rightGrid = uigridlayout(right, [9 1]);
rightGrid.RowHeight = {20, '1.1x', 18, '1x', 30, 18, '0.6x', 18, '0.7x'};
rightGrid.Padding = [8 6 8 8];
rightGrid.RowSpacing = 4;

folderTitle = uilabel(rightGrid);
folderTitle.Layout.Row = 1;
folderTitle.FontWeight = 'bold';
folderTitle.Text = '';

stepsTable = uitable(rightGrid);
stepsTable.Layout.Row = 2;
stepsTable.RowName = {};
stepsTable.ColumnName = {'Step', 'Result'};
stepsTable.ColumnWidth = {'auto', 230};
stepsTable.ColumnEditable = false;

errorLabel = uilabel(rightGrid);
errorLabel.Layout.Row = 3;
errorLabel.FontWeight = 'bold';
errorLabel.Text = 'Error';

errorArea = uitextarea(rightGrid);
errorArea.Layout.Row = 4;
errorArea.Editable = 'off';

errorButtons = uigridlayout(rightGrid, [1 3]);
errorButtons.Layout.Row = 5;
errorButtons.ColumnWidth = {170, 90, '1x'};
errorButtons.Padding = [0 0 0 0];
errorButtons.ColumnSpacing = 8;
fullButton = uibutton(errorButtons, 'push');
fullButton.Layout.Column = 1;
fullButton.Text = 'Show full message';
fullButton.ButtonPushedFcn = @(~, ~) toggleFull();
copyButton = uibutton(errorButtons, 'push');
copyButton.Layout.Column = 2;
copyButton.Text = 'Copy';
copyButton.Tooltip = 'Copy the message shown to the clipboard.';
copyButton.ButtonPushedFcn = @(~, ~) copyMessage();

warningLabel = uilabel(rightGrid);
warningLabel.Layout.Row = 6;
warningLabel.FontWeight = 'bold';
warningLabel.Text = 'Warnings';

warningArea = uitextarea(rightGrid);
warningArea.Layout.Row = 7;
warningArea.Editable = 'off';

filesLabel = uilabel(rightGrid);
filesLabel.Layout.Row = 8;
filesLabel.FontWeight = 'bold';
filesLabel.Text = 'Files created';

filesArea = uitextarea(rightGrid);
filesArea.Layout.Row = 9;
filesArea.Editable = 'off';

state = struct('visible', zeros(0, 1), 'current', NaN, 'showFull', false);

initializeUmitTheme(fig);
colors = iColors(fig);
% Tables keep their white background in every theme, so their rows always take the
% darker colours.
tableColors = iColors(fig, true);
titleLabel.FontColor = colors.(report.severity);

fillFolders();
fig.UserData = struct('Report', report, 'FolderTable', folderTable, 'StepsTable', stepsTable, ...
    'ErrorArea', errorArea, 'WarningArea', warningArea, 'FilesArea', filesArea, ...
    'FullButton', fullButton, 'CopyButton', copyButton, 'ExportButton', exportButton, ...
    'OnlyIssues', onlyIssues, 'TitleLabel', titleLabel, 'FolderTitle', folderTitle, ...
    'SelectFolder', @selectFolder, 'ExportTo', @exportTo);

    % ---- callbacks --------------------------------------------------------------------

    function fillFolders()
        mask = true(height(folders), 1);
        if onlyIssues.Value
            mask = isIssue;
        end
        state.visible = find(mask);
        issuesText = strings(height(folders), 1);
        for k = 1:height(folders)
            parts = strings(0, 1);
            if folders.HasError(k)
                parts(end+1) = "error"; %#ok<AGROW>
            end
            if folders.NWarnings(k) > 0
                parts(end+1) = sprintf("%d warning(s)", folders.NWarnings(k)); %#ok<AGROW>
            end
            issuesText(k) = strjoin(parts, ", ");
        end
        rows = state.visible;
        statusShown = replace(folders.Status, "completed with errors", "with errors");
        data = table(folders.Folder(rows), statusShown(rows), folders.StepsText(rows), ...
            folders.NFiles(rows), issuesText(rows), ...
            'VariableNames', {'Folder', 'Status', 'Steps', 'Files', 'Issues'});
        folderTable.Data = data;

        removeStyle(folderTable);
        for k = 1:numel(rows)
            status = folders.Status(rows(k));
            if folders.HasError(rows(k)) || status == "failed"
                addStyle(folderTable, uistyle('FontColor', tableColors.err), 'row', k);
            elseif status == "completed with errors" || folders.NWarnings(rows(k)) > 0
                addStyle(folderTable, uistyle('FontColor', tableColors.warn), 'row', k);
            elseif any(status == ["skipped", "cancelled", "not run"])
                addStyle(folderTable, uistyle('FontColor', tableColors.neutral), 'row', k);
            end
        end

        if isempty(rows)
            showFolder(NaN);
        else
            first = find(folders.HasError(rows), 1);
            if isempty(first)
                first = find(folders.NWarnings(rows) > 0, 1);
            end
            if isempty(first)
                first = 1;
            end
            selectRow(first);
        end
    end

    function selectRow(row)
        try
            folderTable.Selection = row;
        catch
        end
        showFolder(state.visible(row));
    end

    function selectFolder(index)
        % Selects a folder by its index in the run (used by tests).
        row = find(state.visible == index, 1);
        if ~isempty(row)
            selectRow(row);
        end
    end

    function onFolderSelected(event)
        if isempty(event.Indices)
            return
        end
        row = event.Indices(1, 1);
        if row >= 1 && row <= numel(state.visible)
            showFolder(state.visible(row));
        end
    end

    function showFolder(index)
        state.current = index;
        state.showFull = false;
        if isnan(index)
            folderTitle.Text = 'No folder';
            stepsTable.Data = table(strings(0, 1), strings(0, 1), 'VariableNames', {'Step', 'Result'});
            errorArea.Value = {''};
            warningArea.Value = {''};
            filesArea.Value = {''};
            fullButton.Enable = 'off';
            copyButton.Enable = 'off';
            return
        end

        folderTitle.Text = char(folders.Folder(index) + "   (" + folders.Status(index) + ")");

        S = report.steps(report.steps.FolderIndex == index, :);
        stepsTable.Data = table(S.Step, S.Outcome, 'VariableNames', {'Step', 'Result'});
        removeStyle(stepsTable);
        for k = 1:height(S)
            if S.Outcome(k) == "Failed"
                addStyle(stepsTable, uistyle('FontColor', tableColors.err), 'row', k);
            elseif S.Outcome(k) ~= "Run"
                addStyle(stepsTable, uistyle('FontColor', tableColors.neutral), 'row', k);
            end
        end

        showMessage();

        W = report.warnings(report.warnings.FolderIndex == index, :);
        if isempty(W)
            warningArea.Value = {'None'};
        else
            lines = strings(0, 1);
            for k = 1:height(W)
                lines = [lines; W.Step(k) + ": " + W.Message(k)]; %#ok<AGROW>
            end
            warningArea.Value = cellstr(splitlines(strjoin(lines, newline)));
        end

        F = report.files(report.files.FolderIndex == index & ~report.files.IsTemporary, :);
        if isempty(F)
            filesArea.Value = {'None'};
        else
            filesArea.Value = cellstr(F.FileName);
        end
    end

    function showMessage()
        index = state.current;
        shortText = folders.ShortMessage(index);
        fullText = folders.LongMessage(index);
        if shortText == "" && fullText == ""
            errorLabel.Text = 'Error';
            errorArea.Value = {'No errors in this folder.'};
            fullButton.Enable = 'off';
            copyButton.Enable = 'off';
            return
        end
        if fullText == ""
            fullText = shortText;
        end
        hasMore = fullText ~= shortText;
        fullButton.Enable = onOff(hasMore);
        copyButton.Enable = 'on';
        if state.showFull
            errorLabel.Text = 'Error (full message)';
            fullButton.Text = 'Show short message';
            errorArea.Value = cellstr(splitlines(fullText));
        else
            errorLabel.Text = 'Error';
            fullButton.Text = 'Show full message';
            errorArea.Value = cellstr(splitlines(shortText));
        end
    end

    function toggleFull()
        state.showFull = ~state.showFull;
        showMessage();
    end

    function copyMessage()
        clipboard('copy', strjoin(string(errorArea.Value), newline));
    end

    function exportReport()
        startFolder = pwd;
        if ~isempty(folders) && height(folders) > 0 && isfolder(char(folders.Path(1)))
            startFolder = char(folders.Path(1));
        end
        suggested = fullfile(startFolder, ['pipelineReport_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')) '.txt']);
        [name, folder] = uiputfile({'*.txt', 'Text report (*.txt)'}, 'Export report', suggested);
        restoreFocusTo(fig);
        if isequal(name, 0)
            return
        end
        exportTo(fullfile(folder, name));
    end

    function exportTo(file)
        try
            written = PipelineRunReport.exportText(report, file);
        catch exception
            uialert(fig, exception.message, 'Report not exported', 'Icon', 'error');
            return
        end
        try
            uialert(fig, sprintf('Report saved to:\n%s', written), 'Report exported', 'Icon', 'success');
        catch
            % The report is written; the confirmation is a courtesy.
        end
    end
end

function iClose(fig, closeFcn)
if ~isempty(closeFcn)
    closeFcn();
elseif isvalid(fig)
    delete(fig);
end
end

function mask = iIssueMask(folders)
mask = folders.HasError | folders.NWarnings > 0 | ...
    ismember(folders.Status, ["failed", "completed with errors", "cancelled", "unknown"]) | ...
    (folders.Status == "skipped" & strlength(folders.ShortMessage) > 0);
end

function colors = iColors(fig, forceLight)
if nargin < 2
    forceLight = false;
end
dark = ~forceLight && isappdata(fig, 'UmitTheme') && strcmp(getappdata(fig, 'UmitTheme'), 'dark');
if dark
    colors = struct('ok', [0.45 0.82 0.55], 'warn', [0.94 0.69 0.24], ...
        'err', [1.00 0.54 0.54], 'neutral', [0.72 0.72 0.72]);
else
    colors = struct('ok', [0.18 0.62 0.27], 'warn', [0.76 0.50 0.00], ...
        'err', [0.82 0.26 0.26], 'neutral', [0.37 0.39 0.41]);
end
end

function text = onOff(flag)
if flag
    text = 'on';
else
    text = 'off';
end
end
