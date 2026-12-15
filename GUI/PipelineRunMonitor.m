classdef PipelineRunMonitor < handle
    %PIPELINERUNMONITOR Folder and step status of one pipeline run, for the HTML panels.
    %
    %   The PipelineManagerTool progress callback feeds every event of
    %   PipelineManager.executePipeline to HANDLEEVENT; PAYLOAD returns what
    %   the graph and execution-order panels draw: a status per folder (one dot
    %   each), counts, and per step how many folders are done or failed.
    %
    %   The monitor keeps no handle to the app or to the manager and has no
    %   graphics, so it is tested on its own.
    %
    %   Folder status: 'waiting', 'running', 'done', 'failed', 'skipped',
    %   'cancelled'. A step that is skipped inside a folder (an existing file
    %   is reused) counts as done.
    %
    %   See also PipelineManagerTool, PipelineManager.executePipeline.

    properties (SetAccess = private)
        FolderNames string = strings(0, 1)
        FolderPaths string = strings(0, 1)
        FolderStatus string = strings(0, 1)
        CurrentFolder double = NaN
        RunningStepID double = NaN
        IsActive logical = false
        IsFinished logical = false
        % How the run ended, once it has: 'completed', 'completed_with_errors',
        % 'failed', 'skipped' (nothing to run) or 'cancelled'; '' while running.
        Outcome string = ""
    end

    properties (Access = private)
        StepIDs double = zeros(0, 1)
        StepDone double = zeros(0, 1)
        StepFailedFolders cell = cell(0, 1)
    end

    methods
        function begin(obj, saveFolders)
            %BEGIN Start a run; SAVEFOLDERS (optional) names the folders up front.
            obj.reset();
            obj.IsActive = true;
            if nargin >= 2 && ~isempty(saveFolders)
                paths = string(saveFolders(:));
                obj.FolderPaths = paths;
                obj.FolderNames = PipelineRunMonitor.leafName(paths);
                obj.FolderStatus = repmat("waiting", numel(paths), 1);
            end
        end

        function reset(obj)
            %RESET Forget everything.
            obj.FolderNames = strings(0, 1);
            obj.FolderPaths = strings(0, 1);
            obj.FolderStatus = strings(0, 1);
            obj.CurrentFolder = NaN;
            obj.RunningStepID = NaN;
            obj.IsActive = false;
            obj.IsFinished = false;
            obj.Outcome = "";
            obj.StepIDs = zeros(0, 1);
            obj.StepDone = zeros(0, 1);
            obj.StepFailedFolders = cell(0, 1);
        end

        function handleEvent(obj, evt)
            %HANDLEEVENT Update the status from one progress event.
            if isempty(evt) || ~isstruct(evt) || ~isfield(evt, 'type')
                return
            end

            switch lower(char(string(evt.type)))
                case 'runstarted'
                    if ~obj.IsActive
                        obj.reset();
                        obj.IsActive = true;
                    end
                    obj.IsFinished = false;
                    nFolders = PipelineRunMonitor.numberField(evt, 'numFolders', NaN);
                    if ~isnan(nFolders)
                        obj.growTo(nFolders);
                    end

                case 'folderstarted'
                    idx = PipelineRunMonitor.numberField(evt, 'folderIndex', NaN);
                    if isnan(idx)
                        return
                    end
                    obj.growTo(idx);
                    obj.nameFolder(idx, evt);
                    obj.FolderStatus(idx) = "running";
                    obj.CurrentFolder = idx;
                    obj.RunningStepID = NaN;

                case 'folderskipped'
                    idx = PipelineRunMonitor.numberField(evt, 'folderIndex', NaN);
                    if isnan(idx)
                        return
                    end
                    obj.growTo(idx);
                    obj.nameFolder(idx, evt);
                    obj.FolderStatus(idx) = "skipped";

                case 'folderfinished'
                    idx = PipelineRunMonitor.numberField(evt, 'folderIndex', obj.CurrentFolder);
                    if isnan(idx)
                        return
                    end
                    obj.growTo(idx);
                    obj.nameFolder(idx, evt);
                    status = "done";
                    if isfield(evt, 'status')
                        text = lower(char(string(evt.status)));
                        if contains(text, {'fail', 'partial', 'error'})
                            status = "failed";
                        end
                    end
                    obj.FolderStatus(idx) = status;
                    obj.RunningStepID = NaN;

                case 'stepstarted'
                    obj.RunningStepID = PipelineRunMonitor.numberField(evt, 'stepID', NaN);

                case {'stepfinished', 'stepskipped'}
                    id = PipelineRunMonitor.numberField(evt, 'stepID', obj.RunningStepID);
                    if ~isnan(id)
                        k = obj.stepIndex(id);
                        obj.StepDone(k) = obj.StepDone(k) + 1;
                    end
                    obj.RunningStepID = NaN;

                case 'stepfailed'
                    id = PipelineRunMonitor.numberField(evt, 'stepID', obj.RunningStepID);
                    if ~isnan(id) && ~isnan(obj.CurrentFolder)
                        k = obj.stepIndex(id);
                        obj.StepFailedFolders{k} = unique([obj.StepFailedFolders{k}, obj.CurrentFolder]);
                    end
                    obj.RunningStepID = NaN;

                case 'runcancelled'
                    if ~isnan(obj.CurrentFolder) && obj.CurrentFolder <= numel(obj.FolderStatus) && ...
                            obj.FolderStatus(obj.CurrentFolder) == "running"
                        obj.FolderStatus(obj.CurrentFolder) = "cancelled";
                    end
                    obj.finish("cancelled");

                case 'runfinished'
                    % The run status ("completed", "completed_with_errors", "failed",
                    % "skipped") is the status of the event.
                    outcome = "completed";
                    if isfield(evt, 'status') && strlength(string(evt.status)) > 0
                        outcome = lower(string(evt.status));
                    end
                    obj.finish(outcome);

                case 'runfailed'
                    % A run rejected before any folder started has nothing to show.
                    if isnan(obj.CurrentFolder) && all(obj.FolderStatus == "waiting")
                        obj.reset();
                    else
                        obj.finish("failed");
                    end
            end
        end

        function payload = payload(obj)
            %PAYLOAD Struct for the HTML panels (see the class help).
            n = numel(obj.FolderStatus);
            folders = struct('name', cellstr(obj.FolderNames), ...
                'status', cellstr(obj.FolderStatus));
            if n == 0
                folders = struct('name', {}, 'status', {});
            end

            counts = struct( ...
                'done', sum(obj.FolderStatus == "done"), ...
                'running', sum(obj.FolderStatus == "running"), ...
                'waiting', sum(obj.FolderStatus == "waiting"), ...
                'skipped', sum(obj.FolderStatus == "skipped"), ...
                'failed', sum(obj.FolderStatus == "failed"), ...
                'cancelled', sum(obj.FolderStatus == "cancelled"));

            steps = struct('stepID', {}, 'done', {}, 'failed', {}, 'running', {}, 'exceptions', {});
            for k = 1:numel(obj.StepIDs)
                failedFolders = obj.StepFailedFolders{k};
                exceptions = struct('name', {}, 'status', {});
                if obj.StepIDs(k) == obj.RunningStepID && ~isnan(obj.CurrentFolder) && ...
                        obj.CurrentFolder <= n
                    exceptions(end+1) = struct('name', char(obj.FolderNames(obj.CurrentFolder)), ...
                        'status', 'running'); %#ok<AGROW>
                end
                for f = failedFolders(failedFolders <= n)
                    exceptions(end+1) = struct('name', char(obj.FolderNames(f)), ...
                        'status', 'failed'); %#ok<AGROW>
                end
                steps(end+1) = struct( ...
                    'stepID', obj.StepIDs(k), ...
                    'done', obj.StepDone(k), ...
                    'failed', numel(failedFolders), ...
                    'running', obj.StepIDs(k) == obj.RunningStepID, ...
                    'exceptions', exceptions); %#ok<AGROW>
            end

            currentName = '';
            if ~isnan(obj.CurrentFolder) && obj.CurrentFolder <= n
                currentName = char(obj.FolderNames(obj.CurrentFolder));
            end

            payload = struct( ...
                'isActive', obj.IsActive, ...
                'isFinished', obj.IsFinished, ...
                'outcome', char(obj.Outcome), ...
                'numFolders', n, ...
                'currentFolderIndex', obj.CurrentFolder, ...
                'currentFolderName', currentName, ...
                'runningStepID', obj.RunningStepID, ...
                'counts', counts, ...
                'folders', folders, ...
                'steps', steps);
            if isnan(payload.currentFolderIndex)
                payload.currentFolderIndex = [];
            end
            if isnan(payload.runningStepID)
                payload.runningStepID = [];
            end
        end
    end

    methods (Access = private)
        function finish(obj, outcome)
            obj.IsActive = false;
            obj.IsFinished = true;
            obj.Outcome = string(outcome);
            obj.RunningStepID = NaN;
        end

        function growTo(obj, n)
            have = numel(obj.FolderStatus);
            if n <= have
                return
            end
            extra = (have + 1:n).';
            obj.FolderNames = [obj.FolderNames; "Folder " + string(extra)];
            obj.FolderPaths = [obj.FolderPaths; strings(numel(extra), 1)];
            obj.FolderStatus = [obj.FolderStatus; repmat("waiting", numel(extra), 1)];
        end

        function nameFolder(obj, idx, evt)
            if isfield(evt, 'saveFolder') && strlength(string(evt.saveFolder)) > 0
                path = string(evt.saveFolder);
                obj.FolderPaths(idx) = path;
                obj.FolderNames(idx) = PipelineRunMonitor.leafName(path);
            end
        end

        function k = stepIndex(obj, id)
            k = find(obj.StepIDs == id, 1);
            if isempty(k)
                obj.StepIDs(end+1, 1) = id;
                obj.StepDone(end+1, 1) = 0;
                obj.StepFailedFolders{end+1, 1} = zeros(1, 0);
                k = numel(obj.StepIDs);
            end
        end
    end

    methods (Static, Access = private)
        function value = numberField(evt, name, fallback)
            value = fallback;
            if isfield(evt, name) && ~isempty(evt.(name)) && isnumeric(evt.(name)) && ...
                    isscalar(evt.(name)) && ~isnan(evt.(name))
                value = double(evt.(name));
            end
        end

        function names = leafName(paths)
            paths = string(paths);
            names = strings(size(paths));
            for k = 1:numel(paths)
                p = regexprep(char(paths(k)), '[\\/]+$', '');
                [~, leaf, ext] = fileparts(p);
                names(k) = string([leaf ext]);
            end
        end
    end
end
