classdef PipelineRunReport
    %PIPELINERUNREPORT The summary of one pipeline run, reduced to what matters.
    %
    %   REPORT = PipelineRunReport.fromResult(RESULT) turns the struct returned by
    %   PipelineManager.executePipeline into what the Pipeline Summary window
    %   shows and what the exported report holds:
    %
    %     outcome, outcomeText, severity   how the run ended and its colour class
    %     counts                           folders by outcome, warnings, files
    %     headline                         one sentence with the counts
    %     folders                          one row per folder (status, steps, files,
    %                                      issues, short and full error message)
    %     steps                            what happened to each step in each folder
    %     warnings                         step warnings and unsaved final outputs
    %     files                            files created, per folder
    %
    %   TEXT = PipelineRunReport.toText(REPORT) is the plain-text report written for
    %   troubleshooting (full, untruncated error messages included), and
    %   PipelineRunReport.exportText(REPORT, FILE) writes it.
    %
    %   Nothing here needs a window or a PipelineManager, and nothing throws on a
    %   partial result: missing parts are simply empty.
    %
    %   See also PipelineManager.executePipeline, pipelineRunSummaryWindow.

    methods (Static)

        function report = fromResult(result)
            %FROMRESULT Build the report of a run result.

            if ~isstruct(result) || ~isscalar(result)
                result = struct();
            end

            report = struct();
            status = "unknown";
            if isfield(result, 'status') && ~isempty(result.status)
                status = lower(strtrim(string(result.status(1))));
            end
            [report.outcomeText, report.severity] = PipelineRunReport.outcomeInfo(status);
            report.outcome = char(status);

            report.startedOn = iField(result, 'startedOn', NaT);
            report.finishedOn = iField(result, 'finishedOn', NaT);
            if ~isdatetime(report.startedOn) || ~isscalar(report.startedOn)
                report.startedOn = NaT;
            end
            if ~isdatetime(report.finishedOn) || ~isscalar(report.finishedOn)
                report.finishedOn = NaT;
            end
            durationSeconds = iField(result, 'duration_s', NaN);
            report.durationText = PipelineRunReport.formatDuration(durationSeconds);
            report.outputPolicy = char(string(iField(result, 'leafOutputPolicy', "")));

            log = iTable(result, 'globalPipeLog');
            nFolders = height(log);

            % ---- folders and their labels ------------------------------------------
            paths = iColumn(log, 'SaveFolder', nFolders);
            fullPaths = iField(result, 'saveFolders', strings(0, 1));
            if numel(fullPaths) == nFolders && nFolders > 0
                paths = string(fullPaths(:));   % the log shortens long paths for display
            end
            labels = PipelineRunReport.folderLabels(paths);
            statusText = iColumn(log, 'Status', nFolders);
            shortMessage = iColumn(log, 'Messages_short', nFolders);
            longMessage = iColumn(log, 'Messages_long', nFolders);
            shortMessage(iIsNoError(shortMessage)) = "";
            longMessage(iIsNoError(longMessage)) = "";

            % ---- steps, from the progress events ------------------------------------
            pipelineSteps = PipelineRunReport.pipelineStepList(result);
            steps = PipelineRunReport.stepRows(result, paths, labels);
            steps = PipelineRunReport.addReusedSteps(steps, statusText, pipelineSteps, labels);

            % ---- warnings -----------------------------------------------------------
            warnings = PipelineRunReport.warningRows(result, paths, labels);

            % ---- files --------------------------------------------------------------
            files = PipelineRunReport.fileRows(iTable(result, 'createdFiles'), paths, labels);

            % ---- per-folder row -----------------------------------------------------
            nRun = zeros(nFolders, 1);
            nReused = zeros(nFolders, 1);
            nFailed = zeros(nFolders, 1);
            nBlocked = zeros(nFolders, 1);
            nFiles = zeros(nFolders, 1);
            nWarnings = zeros(nFolders, 1);
            stepsText = strings(nFolders, 1);
            for k = 1:nFolders
                mine = steps.FolderIndex == k;
                nRun(k) = sum(mine & steps.Outcome == "Run");
                nReused(k) = sum(mine & steps.Outcome == "Reused existing output");
                nFailed(k) = sum(mine & steps.Outcome == "Failed");
                nBlocked(k) = sum(mine & startsWith(steps.Outcome, "Not run"));
                nFiles(k) = sum(files.FolderIndex == k & ~files.IsTemporary & files.Exists);
                nWarnings(k) = sum(warnings.FolderIndex == k);
                stepsText(k) = PipelineRunReport.stepsSummary(nRun(k), nReused(k), nFailed(k), nBlocked(k), statusText(k));
            end

            category = strings(nFolders, 1);
            for k = 1:nFolders
                category(k) = PipelineRunReport.folderCategory(statusText(k));
            end
            hasError = (nFailed > 0) | (strlength(shortMessage) > 0 & ...
                ~ismember(category, ["skipped", "not run"]));
            report.folders = table((1:nFolders).', labels(:), paths(:), category(:), stepsText(:), ...
                nRun, nReused, nFailed, nBlocked, nFiles, nWarnings, hasError(:), ...
                shortMessage(:), longMessage(:), ...
                'VariableNames', {'Index', 'Folder', 'Path', 'Status', 'StepsText', ...
                'NRun', 'NReused', 'NFailed', 'NNotRun', 'NFiles', 'NWarnings', 'HasError', ...
                'ShortMessage', 'LongMessage'});
            report.steps = steps;
            report.warnings = warnings;
            report.files = files;

            % ---- counts and headline ------------------------------------------------
            if isfield(result, 'folderSummary') && isstruct(result.folderSummary)
                counts = result.folderSummary;
            else
                counts = PipelineManager.countFolderOutcomes(statusText, nFolders);
            end
            counts.nWarnings = height(warnings);
            counts.nFiles = sum(files.Exists & ~files.IsTemporary);
            counts.nTemporaryFiles = sum(files.Exists & files.IsTemporary);
            report.counts = counts;
            report.headline = PipelineRunReport.headlineText(counts);

            report.pipelineSteps = pipelineSteps;
        end

        function text = toText(report)
            %TOTEXT The plain-text report written for troubleshooting.

            lines = strings(0, 1);
            add = @(varargin) iAppend(varargin{:});

            lines = add(lines, "umIT pipeline run report");
            lines = add(lines, sprintf("Written: %s   MATLAB %s", ...
                char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), version('-release')));
            lines = add(lines, "");
            lines = add(lines, "OUTCOME");
            lines = add(lines, sprintf("  %s", report.outcomeText));
            lines = add(lines, sprintf("  %s", report.headline));
            if report.durationText ~= ""
                lines = add(lines, sprintf("  Duration: %s", report.durationText));
            end
            if ~isnat(report.startedOn)
                lines = add(lines, sprintf("  Started:  %s", char(report.startedOn)));
            end
            if ~isnat(report.finishedOn)
                lines = add(lines, sprintf("  Finished: %s", char(report.finishedOn)));
            end
            if ~isempty(report.outputPolicy)
                lines = add(lines, sprintf("  Final outputs: %s", report.outputPolicy));
            end

            if ~isempty(report.pipelineSteps)
                lines = add(lines, "");
                lines = add(lines, "PIPELINE");
                for k = 1:numel(report.pipelineSteps)
                    lines = add(lines, sprintf("  %2d. %s", k, report.pipelineSteps(k)));
                end
            end

            lines = add(lines, "");
            lines = add(lines, "FOLDERS");
            F = report.folders;
            for k = 1:height(F)
                lines = add(lines, "");
                lines = add(lines, sprintf("[%s] %s", upper(F.Status(k)), F.Folder(k)));
                lines = add(lines, sprintf("  Path: %s", F.Path(k)));
                lines = add(lines, sprintf("  Steps: %s;  files created: %d;  warnings: %d", ...
                    F.StepsText(k), F.NFiles(k), F.NWarnings(k)));

                S = report.steps(report.steps.FolderIndex == F.Index(k), :);
                for j = 1:height(S)
                    lines = add(lines, sprintf("    - %-28s %s", S.Step(j), S.Outcome(j)));
                end

                if F.ShortMessage(k) ~= ""
                    lines = add(lines, "  Message:");
                    lines = add(lines, "    " + F.ShortMessage(k));
                end
                if F.LongMessage(k) ~= "" && F.LongMessage(k) ~= F.ShortMessage(k)
                    lines = add(lines, "  Full message:");
                    lines = add(lines, iIndent(F.LongMessage(k), "    "));
                end

                W = report.warnings(report.warnings.FolderIndex == F.Index(k), :);
                for j = 1:height(W)
                    lines = add(lines, sprintf("  Warning [%s]:", W.Step(j)));
                    lines = add(lines, iIndent(W.Message(j), "    "));
                end

                Fi = report.files(report.files.FolderIndex == F.Index(k), :);
                for j = 1:height(Fi)
                    marker = "";
                    if Fi.IsTemporary(j)
                        marker = " (temporary)";
                    end
                    if ~Fi.Exists(j)
                        marker = marker + " (not found)";
                    end
                    lines = add(lines, sprintf("  Created: %s%s", Fi.FileName(j), marker));
                end
            end

            text = char(strjoin(lines, newline));
        end

        function file = exportText(report, file)
            %EXPORTTEXT Write the plain-text report to FILE (UTF-8).

            file = char(string(file));
            fid = fopen(file, 'w', 'n', 'UTF-8');
            if fid < 0
                error('PipelineRunReport:exportText:CannotWrite', ...
                    'The report could not be written to "%s".', file);
            end
            cleaner = onCleanup(@() fclose(fid));
            fwrite(fid, PipelineRunReport.toText(report), 'char');
            clear cleaner
        end

        function [text, severity] = outcomeInfo(status)
            %OUTCOMEINFO Wording and colour class of a run status.
            %
            %   severity is 'ok', 'warn', 'err' or 'neutral'; the wording is the one
            %   the graph panels use.

            key = lower(strtrim(char(string(status))));
            switch key
                case 'completed'
                    text = 'completed'; severity = 'ok';
                case 'completed_with_errors'
                    text = 'finished with errors'; severity = 'warn';
                case 'failed'
                    text = 'failed'; severity = 'err';
                case 'skipped'
                    text = 'nothing to run'; severity = 'neutral';
                case 'cancelled'
                    text = 'cancelled'; severity = 'neutral';
                otherwise
                    text = strrep(key, '_', ' '); severity = 'neutral';
                    if isempty(text)
                        text = 'unknown';
                    end
            end
        end

        function text = formatDuration(seconds)
            %FORMATDURATION "12 min 3 s", "45 s" or "1 h 2 min"; '' when unknown.
            text = "";
            if ~isnumeric(seconds) || ~isscalar(seconds) || ~isfinite(seconds)
                return
            end
            total = round(seconds);
            h = floor(total / 3600);
            m = floor(mod(total, 3600) / 60);
            s = mod(total, 60);
            if h > 0
                text = sprintf("%d h %d min", h, m);
            elseif m > 0
                text = sprintf("%d min %d s", m, s);
            else
                text = sprintf("%d s", s);
            end
        end

        function labels = folderLabels(paths)
            %FOLDERLABELS Short, unique names for folders: the last part of the path.
            %
            %   Two folders with the same last part are told apart by the part
            %   before it.

            paths = string(paths(:));
            n = numel(paths);
            parts = cell(n, 1);
            for k = 1:n
                p = regexprep(char(paths(k)), '[\\/]+$', '');
                parts{k} = string(regexp(p, '[\\/]+', 'split'));
                parts{k} = parts{k}(strlength(parts{k}) > 0);
            end
            available = cellfun(@numel, parts);
            depth = ones(n, 1);
            labels = strings(n, 1);
            for pass = 1:max([1; available(:)])
                for k = 1:n
                    if isempty(parts{k})
                        labels(k) = paths(k);
                    else
                        take = min(depth(k), numel(parts{k}));
                        labels(k) = strjoin(parts{k}(end - take + 1:end), "/");
                    end
                end
                [~, ~, group] = unique(lower(labels), 'stable');
                duplicated = accumarray(group(:), 1);
                canGrow = duplicated(group(:)) > 1 & depth < available(:);
                if ~any(canGrow)
                    break
                end
                depth(canGrow) = depth(canGrow) + 1;
            end
        end

        function category = folderCategory(statusText)
            %FOLDERCATEGORY Display category of a folder's log status.
            switch lower(strtrim(char(string(statusText))))
                case 'completed'
                    category = "completed";
                case 'partially executed'
                    category = "completed with errors";
                case 'failed'
                    category = "failed";
                case 'skipped'
                    category = "skipped";
                case 'cancelled'
                    category = "cancelled";
                case 'not run'
                    category = "not run";
                otherwise
                    category = lower(strtrim(string(statusText)));
                    if strlength(category) == 0
                        category = "unknown";
                    end
            end
        end

        function text = stepsSummary(nRun, nReused, nFailed, nBlocked, folderStatus)
            %STEPSSUMMARY "5 run", "all reused", "2 run, 1 failed, 2 not run".
            if nRun + nReused + nFailed + nBlocked == 0
                text = "";
                if any(strcmpi(string(folderStatus), ["Skipped", "Not run", "Cancelled"]))
                    text = lower(string(folderStatus));
                end
                return
            end
            if nRun == 0 && nFailed == 0 && nBlocked == 0
                text = "all reused";
                return
            end
            parts = strings(0, 1);
            if nRun > 0, parts(end+1) = sprintf("%d run", nRun); end
            if nReused > 0, parts(end+1) = sprintf("%d reused", nReused); end
            if nFailed > 0, parts(end+1) = sprintf("%d failed", nFailed); end
            if nBlocked > 0, parts(end+1) = sprintf("%d not run", nBlocked); end
            text = strjoin(parts, ", ");
        end

        function text = headlineText(counts)
            %HEADLINETEXT One sentence with the folder counts, warnings and files.
            parts = strings(0, 1);
            parts(end+1) = sprintf("%d folder(s)", counts.nSelected);
            outcomes = strings(0, 1);
            if counts.nCompleted > 0, outcomes(end+1) = sprintf("%d completed", counts.nCompleted); end
            if counts.nCompletedWithErrors > 0, outcomes(end+1) = sprintf("%d with errors", counts.nCompletedWithErrors); end
            if counts.nFailed > 0, outcomes(end+1) = sprintf("%d failed", counts.nFailed); end
            if counts.nSkipped > 0, outcomes(end+1) = sprintf("%d skipped", counts.nSkipped); end
            if counts.nCancelled > 0, outcomes(end+1) = sprintf("%d cancelled", counts.nCancelled); end
            if counts.nNotRun > 0, outcomes(end+1) = sprintf("%d not run", counts.nNotRun); end
            if isfield(counts, 'nOther') && counts.nOther > 0, outcomes(end+1) = sprintf("%d other", counts.nOther); end
            if ~isempty(outcomes)
                parts(1) = parts(1) + ": " + strjoin(outcomes, ", ");
            end
            parts(end+1) = sprintf("%d warning(s)", counts.nWarnings);
            parts(end+1) = sprintf("%d file(s) created", counts.nFiles);
            text = strjoin(parts, ". ") + ".";
        end

        function T = addReusedSteps(T, folderStatus, pipelineSteps, labels)
            %ADDREUSEDSTEPS Steps of a folder that ran nothing because every output existed.
            %
            %   When all outputs of a pipeline already exist, a folder completes
            %   without any step being logged. Such a folder (completed, no step
            %   rows) is listed with every step of the pipeline as reused.

            if isempty(pipelineSteps)
                return
            end
            for k = 1:numel(folderStatus)
                isCompleted = strcmpi(strtrim(folderStatus(k)), "Completed");
                if isCompleted && ~any(T.FolderIndex == k)
                    n = numel(pipelineSteps);
                    extra = table(repmat(k, n, 1), repmat(labels(k), n, 1), pipelineSteps(:), ...
                        pipelineSteps(:), repmat("Reused existing output", n, 1), ...
                        repmat("", n, 1), repmat("", n, 1), ...
                        'VariableNames', T.Properties.VariableNames);
                    T = [T; extra]; %#ok<AGROW>
                end
            end
            if ~isempty(T)
                [~, order] = sortrows([T.FolderIndex, (1:height(T)).']);
                T = T(order, :);
            end
        end

        function T = stepRows(result, paths, labels)
            %STEPROWS What happened to each step in each folder.
            %
            %   From the step log of the run (result.stepLog) when it has one,
            %   otherwise from the progress events.

            folderIndex = zeros(0, 1);
            folder = strings(0, 1);
            step = strings(0, 1);
            func = strings(0, 1);
            outcome = strings(0, 1);
            message = strings(0, 1);
            fullMessage = strings(0, 1);
            keys = strings(0, 1);

            L = iTable(result, 'stepLog');
            progressLog = iField(result, 'progressLog', []);
            if ~isempty(L) && all(ismember({'NodeTag', 'Status', 'FolderIndex'}, L.Properties.VariableNames))
                for k = 1:height(L)
                    idx = double(L.FolderIndex(k));
                    if ~(idx >= 1 && idx <= numel(paths))
                        continue
                    end
                    folderIndex(end+1, 1) = idx; %#ok<AGROW>
                    folder(end+1, 1) = labels(idx); %#ok<AGROW>
                    step(end+1, 1) = iCell(L, {'NodeTag'}, k); %#ok<AGROW>
                    func(end+1, 1) = iCell(L, {'FunctionName'}, k); %#ok<AGROW>
                    outcome(end+1, 1) = PipelineRunReport.stepOutcome(iCell(L, {'Status'}, k)); %#ok<AGROW>
                    shortText = iCell(L, {'Messages_short'}, k);
                    longText = iCell(L, {'Messages'}, k);
                    if iIsNoError(shortText), shortText = ""; end
                    if iIsNoError(longText), longText = ""; end
                    message(end+1, 1) = shortText; %#ok<AGROW>
                    fullMessage(end+1, 1) = longText; %#ok<AGROW>
                end
            elseif isstruct(progressLog) && ~isempty(progressLog) && isfield(progressLog, 'type')
                for k = 1:numel(progressLog)
                    e = progressLog(k);
                    type = lower(char(string(e.type)));
                    if ~ismember(type, {'stepfinished', 'stepskipped', 'stepfailed'})
                        continue
                    end
                    idx = iFolderIndex(e, paths);
                    if isnan(idx)
                        continue
                    end
                    what = PipelineRunReport.stepOutcome(string(e.status));
                    stepTag = string(e.stepTag);
                    key = sprintf("%d|%s", idx, stepTag);
                    at = find(keys == key, 1);
                    if isempty(at)
                        at = numel(keys) + 1;
                        keys(at, 1) = key;
                    end
                    folderIndex(at, 1) = idx;
                    folder(at, 1) = labels(idx);
                    step(at, 1) = stepTag;
                    func(at, 1) = string(e.functionName);
                    outcome(at, 1) = what;
                    message(at, 1) = string(e.message);
                    fullMessage(at, 1) = string(e.message);
                end
            end

            T = table(folderIndex, folder, step, func, outcome, message, fullMessage, ...
                'VariableNames', {'FolderIndex', 'Folder', 'Step', 'Function', 'Outcome', ...
                'Message', 'FullMessage'});
            if ~isempty(T)
                [~, order] = sortrows([T.FolderIndex, (1:height(T)).']);
                T = T(order, :);
            end
        end

        function what = stepOutcome(status)
            %STEPOUTCOME Wording of a step's log status.
            switch lower(strtrim(char(string(status))))
                case {'executed', 'completed'}
                    what = "Run";
                case 'skipped_preloaded'
                    what = "Reused existing output";
                case 'skipped_upstream_failed'
                    what = "Not run (an earlier step failed)";
                case 'failed'
                    what = "Failed";
                otherwise
                    what = string(strtrim(char(string(status))));
            end
        end

        function T = warningRows(result, paths, labels)
            %WARNINGROWS Step warnings, plus final outputs that were reported but not saved.

            folderIndex = zeros(0, 1);
            folder = strings(0, 1);
            step = strings(0, 1);
            message = strings(0, 1);

            W = iTable(result, 'stepWarnings');
            for k = 1:height(W)
                idx = iMatchFolder(iCell(W, {'SaveFolder', 'saveFolder'}, k), paths);
                folderIndex(end+1, 1) = idx; %#ok<AGROW>
                folder(end+1, 1) = iLabel(labels, idx); %#ok<AGROW>
                step(end+1, 1) = iCell(W, {'StepTag', 'stepTag', 'Step'}, k); %#ok<AGROW>
                message(end+1, 1) = iCell(W, {'Message', 'message'}, k); %#ok<AGROW>
            end

            U = iTable(result, 'unsavedFinalOutputs');
            for k = 1:height(U)
                idx = iMatchFolder(iCell(U, {'SaveFolder', 'saveFolder'}, k), paths);
                outputName = iCell(U, {'OutputName', 'outputName', 'Output'}, k);
                folderIndex(end+1, 1) = idx; %#ok<AGROW>
                folder(end+1, 1) = iLabel(labels, idx); %#ok<AGROW>
                step(end+1, 1) = iCell(U, {'StepTag', 'stepTag', 'Step'}, k); %#ok<AGROW>
                message(end+1, 1) = sprintf('The final output "%s" was reported but not saved.', outputName); %#ok<AGROW>
            end

            T = table(folderIndex, folder, step, message, ...
                'VariableNames', {'FolderIndex', 'Folder', 'Step', 'Message'});
        end

        function T = fileRows(created, paths, labels)
            %FILEROWS Files created in the run.
            folderIndex = zeros(0, 1);
            folder = strings(0, 1);
            fileName = strings(0, 1);
            filePath = strings(0, 1);
            isTemporary = false(0, 1);
            exists = false(0, 1);

            for k = 1:height(created)
                idx = iMatchFolder(iCell(created, {'SaveFolder', 'saveFolder'}, k), paths);
                folderIndex(end+1, 1) = idx; %#ok<AGROW>
                folder(end+1, 1) = iLabel(labels, idx); %#ok<AGROW>
                fileName(end+1, 1) = iCell(created, {'FileName', 'fileName'}, k); %#ok<AGROW>
                filePath(end+1, 1) = iCell(created, {'FilePath', 'filePath'}, k); %#ok<AGROW>
                isTemporary(end+1, 1) = iFlag(created, 'IsTemporary', k, false); %#ok<AGROW>
                exists(end+1, 1) = iFlag(created, 'FileExists', k, true); %#ok<AGROW>
            end

            T = table(folderIndex, folder, fileName, filePath, isTemporary, exists, ...
                'VariableNames', {'FolderIndex', 'Folder', 'FileName', 'FilePath', 'IsTemporary', 'Exists'});
        end

        function list = pipelineStepList(result)
            %PIPELINESTEPLIST The steps of the pipeline in run order, when the result has them.
            list = strings(0, 1);
            if ~isfield(result, 'executionPlan') || ~isstruct(result.executionPlan) || ...
                    ~isfield(result.executionPlan, 'nodeTable') || ~istable(result.executionPlan.nodeTable)
                return
            end
            N = result.executionPlan.nodeTable;
            names = N.Properties.VariableNames;
            if ~ismember('runIndex', names) || ~ismember('stepName', names)
                return
            end
            run = N.runIndex;
            if iscell(run), run = cellfun(@(x) double(x), run); end
            keep = isfinite(run);
            if ~any(keep)
                return
            end
            [~, order] = sort(run(keep));
            stepNames = string(N.stepName(keep));
            funcNames = stepNames;
            if ismember('functionName', names)
                funcNames = string(N.functionName(keep));
            end
            stepNames = stepNames(order);
            funcNames = funcNames(order);
            list = stepNames;
            differs = ~strcmpi(stepNames, funcNames);
            list(differs) = stepNames(differs) + " (" + funcNames(differs) + ")";
        end
    end
end

% ---- helpers ---------------------------------------------------------------------

function value = iField(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = default;
end
end

function T = iTable(s, name)
T = table();
if isstruct(s) && isfield(s, name) && istable(s.(name))
    T = s.(name);
end
end

function col = iColumn(T, name, n)
col = strings(n, 1);
if istable(T) && ismember(name, T.Properties.VariableNames) && height(T) == n
    values = T.(name);
    for k = 1:n
        col(k) = iToString(values, k);
    end
end
end

function text = iToString(values, k)
if iscell(values)
    value = values{k};
else
    value = values(k);
end
if ischar(value)
    text = string(value);
elseif iscellstr(value) || isstring(value)
    text = strjoin(string(value(:)).', newline);
elseif isnumeric(value) || islogical(value)
    text = string(value);
else
    text = "";
end
text = string(text);
if numel(text) > 1
    text = strjoin(text, newline);
end
end

function text = iCell(T, names, k)
text = "";
for n = 1:numel(names)
    if ismember(names{n}, T.Properties.VariableNames) && k <= height(T)
        text = iToString(T.(names{n}), k);
        return
    end
end
end

function value = iFlag(T, name, k, default)
value = default;
if ismember(name, T.Properties.VariableNames) && k <= height(T)
    raw = T.(name)(k);
    if islogical(raw) || isnumeric(raw)
        value = logical(raw);
    end
end
end

function tf = iIsNoError(messages)
trimmed = lower(strtrim(messages));
tf = trimmed == "no errors" | trimmed == "no error";
end

function idx = iFolderIndex(e, paths)
idx = NaN;
if isfield(e, 'folderIndex') && isnumeric(e.folderIndex) && isscalar(e.folderIndex) && ...
        isfinite(e.folderIndex) && e.folderIndex >= 1 && e.folderIndex <= numel(paths)
    idx = double(e.folderIndex);
    return
end
if isfield(e, 'saveFolder')
    m = iMatchFolder(string(e.saveFolder), paths);
    if ~isnan(m)
        idx = m;
    end
end
end

function idx = iMatchFolder(path, paths)
idx = NaN;
if strlength(path) == 0
    return
end
normalize = @(p) lower(regexprep(strrep(char(string(p)), '/', filesep), '[\\/]+$', ''));
hit = find(strcmp(cellfun(normalize, cellstr(paths), 'UniformOutput', false), normalize(path)), 1);
if ~isempty(hit)
    idx = hit;
end
end

function label = iLabel(labels, idx)
if isnan(idx) || idx < 1 || idx > numel(labels)
    label = "";
else
    label = labels(idx);
end
end

function lines = iAppend(lines, new)
lines = [lines; string(new)];
end

function text = iIndent(message, prefix)
parts = splitlines(string(message));
text = strjoin(prefix + parts, newline);
end
