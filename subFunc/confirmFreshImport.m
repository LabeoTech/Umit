function [proceed, archiveOldData] = confirmFreshImport(plan, opts)
%CONFIRMFRESHIMPORT Ask the user to confirm a fresh import into a used SaveFolder.
%
%   [proceed, archiveOldData] = confirmFreshImport(plan, 'ArchiveOldData', tf)
%   [proceed, archiveOldData] = confirmFreshImport(plan, 'ArchiveOldData', tf, ...
%       'Parent', fig)
%
%   PLAN comes from planFreshImport. The dialog states that the folder
%   already contains imported data and what happens to it, and offers:
%       Details           - shows or hides the list of the files that will be
%                           deleted and of those that are kept
%                           (formatFreshImportPlan);
%       Archive + Continue - only when ArchiveOldData is false: proceed with
%                           the archive switched on (ARCHIVEOLDDATA returns
%                           true);
%       Continue          - proceed with the current ArchiveOldData;
%       Cancel            - PROCEED is false (also when the window is closed).
%   It never deletes anything: the importer does, according to its
%   ArchiveOldData parameter. When the user picks Archive + Continue, the
%   caller must apply the returned ARCHIVEOLDDATA to the import step
%   (PipelineManager.setParameterValue).
%
%   Name-Value options:
%       ArchiveOldData - Current value of the import parameter: true says
%                        the old data is archived in a zip before deletion;
%                        false warns that it is deleted for good and offers
%                        Archive + Continue. Default true.
%       Parent         - uifigure to center the dialog on; keyboard focus
%                        returns to it on every exit (restoreFocusTo).
%                        Default none.
%
%   Outputs:
%       proceed        - false when cancelled.
%       archiveOldData - the value to import with (the input value, or true
%                        after Archive + Continue).
%
%   See also formatFreshImportPlan, planFreshImport, applyFreshImport.

arguments
    plan (1,1) struct
    opts.ArchiveOldData (1,1) logical = true
    opts.Parent = []
end

cleanupFocus = onCleanup(@() restoreFocusTo(opts.Parent));  % return focus to the caller on every exit

text = formatFreshImportPlan(plan, opts.ArchiveOldData);
proceed = false;
archiveOldData = opts.ArchiveOldData;
offerArchive = ~opts.ArchiveOldData;

compactHeight = 210;
expandedHeight = 480;
dialog = uifigure('Name', 'Data already imported', 'WindowStyle', 'modal', ...
    'Position', [100 100 580 compactHeight], 'Resize', 'off');
closeDialog = onCleanup(@() iDeleteIfValid(dialog));
parent = opts.Parent;
if ~isempty(parent) && isvalid(parent) && exist('placeAppInsideCaller', 'file') == 2
    try
        placeAppInsideCaller(parent, dialog, 'center');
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

if offerArchive
    columnWidth = {100, '1x', '1x', 100};
else
    columnWidth = {100, '1x', 100};
end
nColumns = numel(columnWidth);
grid = uigridlayout(dialog, [3 nColumns], 'RowHeight', {'1x', 0, 32}, ...
    'ColumnWidth', columnWidth);
message = uilabel(grid, 'Text', text.message, 'WordWrap', 'on', ...
    'VerticalAlignment', 'top');
message.Layout.Row = 1;
message.Layout.Column = [1 nColumns];
detailsArea = uitextarea(grid, 'Value', text.details, 'Editable', 'off');
detailsArea.Layout.Row = 2;
detailsArea.Layout.Column = [1 nColumns];
detailsButton = uibutton(grid, 'Text', 'Details', ...
    'ButtonPushedFcn', @(~, ~) iToggleDetails());
detailsButton.Layout.Row = 3;
detailsButton.Layout.Column = 1;
column = 2;
if offerArchive
    archiveButton = uibutton(grid, 'Text', 'Archive + Continue', ...
        'ButtonPushedFcn', @(~, ~) iClose(true, true));
    archiveButton.Layout.Row = 3;
    archiveButton.Layout.Column = column;
    column = column + 1;
end
continueButton = uibutton(grid, 'Text', 'Continue', ...
    'ButtonPushedFcn', @(~, ~) iClose(true, opts.ArchiveOldData));
continueButton.Layout.Row = 3;
continueButton.Layout.Column = column;
cancelButton = uibutton(grid, 'Text', 'Cancel', ...
    'ButtonPushedFcn', @(~, ~) iClose(false, opts.ArchiveOldData));
cancelButton.Layout.Row = 3;
cancelButton.Layout.Column = nColumns;
dialog.CloseRequestFcn = @(~, ~) iClose(false, opts.ArchiveOldData);

uiwait(dialog);
% Delete now: the nested-function callbacks keep this workspace alive after
% return, and a lingering modal dialog would hide the caller's next dialog.
iDeleteIfValid(dialog);

    function iToggleDetails()
        showing = ~strcmp(detailsButton.Text, 'Details');
        if showing
            grid.RowHeight = {'1x', 0, 32};
            detailsButton.Text = 'Details';
            dialog.Position(4) = compactHeight;
        else
            grid.RowHeight = {110, '1x', 32};
            detailsButton.Text = 'Hide details';
            dialog.Position(4) = expandedHeight;
        end
    end

    function iClose(isProceed, archiveValue)
        proceed = isProceed;
        archiveOldData = archiveValue;
        uiresume(dialog);
    end
end

function iDeleteIfValid(handle)
if isvalid(handle)
    delete(handle);
end
end
