function [report, plan] = prepareFreshImport(SaveFolder, opts)
%PREPAREFRESHIMPORT Importer gate: reset the SaveFolder, archiving the old data or not.
%
%   [report, plan] = prepareFreshImport(SaveFolder, 'ArchiveOldData', tf, 'Origin', name)
%
%   Called by the importers (ImagesClassification, importFromTif) before
%   they write anything. Re-importing into a SaveFolder that already holds
%   an import (planFreshImport.hasPreviousImport) is a FRESH IMPORT (brief
%   section 1.6): every artefact derived from the previous data is deleted.
%   ARCHIVEOLDDATA is the single decision:
%       true  (default) - zip the files to delete (bkp_<timestamp>.zip in
%                         the SaveFolder), then delete them;
%       false           - delete them without a zip.
%   The importers never prompt: a GUI that wants the user's confirmation
%   asks before calling them (confirmFreshImport, DataViewer).
%   Pipelines are not refused (a deviation from brief 1.6, decided
%   2026-10-16): the default keeps the deleted files in a zip.
%   A SaveFolder without a previous import passes through unchanged
%   (REPORT is []), whatever ARCHIVEOLDDATA says.
%
%   Name-Value options:
%       ArchiveOldData     - Logical. Default true.
%       Origin             - Importer name (ledger events).
%       RecordLedgerEvents - See applyFreshImport. Default true.
%
%   See also planFreshImport, applyFreshImport, confirmFreshImport.

arguments
    SaveFolder (1,1) string
    opts.ArchiveOldData (1,1) logical = true
    opts.Origin (1,1) string
    opts.RecordLedgerEvents (1,1) logical = true
end

report = [];
plan = planFreshImport(SaveFolder);
if ~plan.hasPreviousImport
    return
end

if opts.ArchiveOldData
    backup = 'GENBACKUP';
else
    backup = 'ERASE';
end

report = applyFreshImport(SaveFolder, 'Backup', backup, 'Origin', opts.Origin, ...
    'RecordLedgerEvents', opts.RecordLedgerEvents);
end
