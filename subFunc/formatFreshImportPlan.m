function text = formatFreshImportPlan(plan, archiveOldData)
%FORMATFRESHIMPORTPLAN Texts of the fresh-import confirmation (message and details).
%
%   text = formatFreshImportPlan(plan, archiveOldData)
%
%   PLAN comes from planFreshImport. ARCHIVEOLDDATA is the value of the
%   import parameter of the same name (true: the files that are deleted are
%   zipped first; false: they are deleted for good).
%
%   TEXT is a struct with:
%       message  - Short message: the folder already contains imported data,
%                  and what happens to it (char).
%       details  - Cellstr (one line per entry) listing the files that will
%                  be deleted and the files that are kept.
%
%   Pure function (no UI): used by confirmFreshImport.
%
%   See also confirmFreshImport, planFreshImport.

arguments
    plan (1,1) struct
    archiveOldData (1,1) logical
end

if archiveOldData
    consequence = ['Continuing replaces it: the previous data is archived in a ' ...
        'backup zip (bkp_*.zip) in this folder before it is deleted.'];
else
    consequence = ['Continue permanently deletes it. Choose "Archive + Continue" ' ...
        'to keep a copy of it in a backup zip (bkp_*.zip) in this folder.'];
end
text.message = sprintf('This folder already contains imported data.\n\n%s', consequence);

details = {sprintf('%d file(s) will be deleted:', numel(plan.toDelete))};
details = [details, iList(plan.toDelete)];
details = [details, {'', 'Not deleted:'}];
details = [details, {'  Raw acquisition files, the rig/project ledgers and earlier backup zips'}];
if ~isempty(plan.unknown)
    details = [details, {sprintf('  %d unknown item(s):', numel(plan.unknown))}, ...
        iList(plan.unknown, '    ')];
end
text.details = details;
end

function lines = iList(names, indent)
if nargin < 2
    indent = '  ';
end
lines = cellfun(@(n) [indent n], names(:)', 'UniformOutput', false);
end
