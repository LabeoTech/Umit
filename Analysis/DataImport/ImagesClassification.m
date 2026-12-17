function [classifiedFiles, rigResolution] = ImagesClassification(RawFolder, SaveFolder, varargin)
%IMAGESCLASSIFICATION Classify raw interlaced IOS binaries into channels.
%
%   classifiedFiles = ImagesClassification(RawFolder, SaveFolder)
%   classifiedFiles = ImagesClassification(RawFolder, SaveFolder, 'Name', Value, ...)
%   [classifiedFiles, rigResolution] = ImagesClassification(...)
%   info = ImagesClassification('pipelineInfo')
%   outcome = ImagesClassification('preflight', SaveFolder, parameters, context)
%
%   This function reads raw interlaced .bin files produced by the LabeoTech
%   IOS systems, separates the illumination sequence into one .dat file per
%   unique output channel, and writes one shared AcqInfos.mat file in
%   SaveFolder. Rig information is recorded only in the folder rig ledger
%   (UMITRigLedger.json; see UMITRigLedger), never in AcqInfos.mat:
%       - Single-camera data resolve no rig. A first import records an
%         explicit "no rig"; a re-import keeps the existing ledger state.
%       - Dual-camera data use the Active Rig and its active
%         camera-coregistration resource. The transform is applied, the
%         folder is bound to the Rig's snapshots and the coregistration is
%         committed. Without an Active Rig or an active resource (or if the
%         transform cannot be applied), the data are imported WITHOUT
%         coregistration, with a warning: a new folder records "no rig", a
%         bound folder keeps its optics binding without a coregistration.
%       - Re-importing into a SaveFolder that already holds an import is a
%         FRESH IMPORT (prepareFreshImport): every artefact derived from the
%         previous data is deleted (planFreshImport lists them; raw files,
%         ledgers and unknown files are kept), and freshImport events are
%         recorded in the rig ledger (ALL rig commitments reset, binding
%         kept) and, when the folder is bound to a project, in the project
%         ledger. ArchiveOldData is the only decision: true (default) zips
%         the deleted files first, false does not. The function never
%         prompts (DataViewer asks for confirmation before calling it). A dual-camera
%         re-import then rebinds to the Active Rig, whatever rig the folder
%         used before.
%
%   Repeated illumination entries are supported within each camera sequence.
%   For example, Red-Green-Red creates red.dat and green.dat; red.dat stores
%   both Red sequence positions in chronological order and therefore has a
%   higher effective frame rate than green.dat. Repeated output channel tags
%   across cameras are rejected because the current file naming scheme cannot
%   represent the same output tag independently for multiple cameras.
%
%   Timing of a repeated channel: the .dat holds ONE uniform frame rate,
%   FrameRateHz * RepeatCount / nSlots. It is the exact long-run rate (frames
%   per cycle divided by the cycle period; blank slots count in the cycle),
%   but the frames themselves sit at fixed positions of the cycle, so their
%   spacing is uniform only when the repeats are evenly spaced (Red-Green-
%   Red-Green). When they are bunched, a frame's true acquisition time
%   differs from the uniform grid, and the deviation grows with the bunching
%   and with the cycle length. Measured on real recordings with the camera
%   trigger: Red-Green-Fluo-Fluo-Speckle at 38.8 Hz, the Fluo frames are
%   alternately 27 and 102 ms apart (uniform grid: 64.5 ms), up to 19 ms
%   off; Red-Amber-Fluo-Fluo-Fluo at 20 Hz, 53 to 143 ms apart (uniform
%   grid: 83 ms), up to 31 ms off. To get an evenly sampled fast channel,
%   interleave its slots in the cycle. Each repeated channel whose slots are
%   not evenly spaced in the cycle (gaps counted in slots of the whole cycle,
%   blanks included) raises the warning
%   Umitoolbox:ImagesClassification:UnevenRepeatedChannel; the import is
%   not changed. All slots of a repeated channel must
%   share one exposure
%   (Umitoolbox:ImagesClassification:InconsistentRepeatedExposure).
%
%   Blank illumination slots (IlluminationN: blank in info.txt) are
%   triggered but never saved to img_*.bin. Each camera's frame stack holds
%   only its non-blank slots, so the stack is split by the number of
%   non-blank slots, while the channel frame rate is divided by ALL slots of
%   the camera (FrameRateHz includes the blanks). A blank produces no .dat
%   file. This applies to each camera independently, so the two cameras can
%   hold different numbers of saved frames. Acquisitions without a blank are
%   imported exactly as before.
%
%   Exposure of each channel (stored in AcqInfoStream.ImportedChannels and in
%   the .dat header): info.txt from OiS200 V5.4.3 on gives each slot its own
%   exposure (ExposureN of IlluminationN), and that value is used; the
%   general ExposureMsec / ExposureFluoMsec / ExposureSpeckleMsec are ignored
%   because in advanced illumination they do not describe the slots. Legacy
%   info.txt files have no ExposureN: the exposure then comes from the
%   general fields by color (red, amber and green: ExposureMsec; speckle:
%   ExposureSpeckleMsec; other colors: ExposureFluoMsec), as before. Per-slot
%   exposures given for only some of the saved slots are an error
%   (Umitoolbox:ImagesClassification:IncompleteSlotExposure), as is a value
%   that is not a positive number (...:InvalidSlotExposure).
%
%   Inputs:
%       RawFolder  - Path to the folder containing the raw binary
%                    acquisition.
%       SaveFolder - Path to the folder where processed channel files will
%                    be saved.
%
%   Name-Value parameters:
%       BinningSpatial - Spatial binning factor.
%                        Default: 1
%
%       BinningTemp    - Temporal binning factor.
%                        Default: 1
%
%       ArchiveOldData - Archive the old data when the SaveFolder already
%                        holds an import (a fresh import); ignored for an
%                        empty SaveFolder. true zips the files to delete
%                        (bkp_<timestamp>.zip in the SaveFolder) before
%                        deleting them and importing; false deletes them
%                        without a zip.
%                        Default: true
%
%       b_SubROI       - Interactive sub-region selection before sorting
%                        (pre-defined ROI file or drawn rectangle). Not
%                        exposed to PipelineManager.
%                        Default: false
%
%       ApplyRig       - false classifies the raw data only: no Rig is
%                        resolved, the rig ledger is not read or written,
%                        no camera coregistration is applied, DataParams.mat
%                        is not touched, and rigResolution is empty. Used by
%                        calibration workflows that need unregistered source
%                        data. Not exposed to PipelineManager.
%                        Default: true
%
%   Outputs:
%       classifiedFiles - SaveFolder-relative file manifest of outputs saved
%                        in SaveFolder.
%       rigResolution  - Folder rig-ledger summary after the import:
%                        ledgerState, rigUUID, rigID, rigDisplayName,
%                        opticsHash and coregistrationHash (empty when the
%                        folder is not bound), and a nested
%                        cameraCoregistration struct reporting status
%                        ('applied' or 'skipped'), wasApplied, skipReason
%                        ('singleCameraAcquisition', 'noActiveRig',
%                        'noActiveResource' or 'applicationFailed'),
%                        resourceUUID, displayName, fileName,
%                        managedFilePath, and whether DataParams provenance
%                        was recorded.
%
%   Notes:
%       - The returned file manifest uses SaveFolder-relative names.
%       - Imported channel temporal metadata are stored in
%         AcqInfoStream.ImportedChannels. Spatial metadata remain at the top
%         level of AcqInfoStream.
%       - An active resource is never inferred from available or archived
%         Rig resources. A Rig with no active pointer imports without
%         coregistration.
%       - Invalid active-resource metadata or a missing managed file is an
%         error; import never silently substitutes another resource.
%       - Several Active Rigs, or an invalid folder rig ledger, are errors
%         raised before SaveFolder is touched. No Rig is ever created.
%       - AcqInfos.mat is written atomically.
%
%   Preflight (PipelineManager, before any step runs): the 'preflight' call
%   is made once per folder with the context struct PipelineManager builds
%   (RawFolder, StepName, ExpectedFiles; see PipelineManager.validateNodePreflight).
%   It reads only RawFolder/info.txt, with the same illumination-to-channel
%   rules as the import, and:
%       - errors (Umitoolbox:ImagesClassification:ChannelNotProduced) when a
%         step or file source of the pipeline needs a .dat channel this
%         acquisition will not produce; PipelineManager then skips only that
%         folder;
%       - raises the same info.txt-level errors the import would raise
%         (inconsistent repeated exposure, a camera with only blank slots,
%         incomplete or invalid slot exposures, a channel repeated across
%         cameras);
%       - returns outcome.warnings (cellstr) when info.txt is missing or
%         unreadable, or for an unevenly spaced repeated channel, and
%         outcome.producedFiles (cellstr: the channel files and
%         AcqInfos.mat), which PipelineManager uses to offer only the
%         channels this acquisition will produce when a step is added.
%   Nothing in SaveFolder is read or written, and RawFolder "Missing" is
%   ignored. The reading of info.txt is cached per file (path, date, size);
%   "clear ImagesClassification" empties the cache.
%
%   Examples:
%       classifiedFiles = ImagesClassification(rawFolder, saveFolder);
%
%       classifiedFiles = ImagesClassification( ...
%           rawFolder, saveFolder, ...
%           'BinningSpatial', 2, ...
%           'BinningTemp', 4);
%
%       classifiedFiles = ImagesClassification( ...
%           rawFolder, saveFolder, ...
%           'ArchiveOldData', true);

default_Output = {'fluo_475.dat', 'fluo_567.dat', 'fluo.dat', ...
    'red.dat', 'green.dat', 'yellow.dat', 'speckle.dat', 'AcqInfos.mat'};
rigResolution = [];
allowedBinning = 1:8;

if nargin == 1 && (ischar(RawFolder) || (isstring(RawFolder) && isscalar(RawFolder))) ...
        && strcmpi(strtrim(char(string(RawFolder))), 'pipelineInfo')
    classifiedFiles = localPipelineInfo();
    return
end

if nargin >= 1 && (ischar(RawFolder) || (isstring(RawFolder) && isscalar(RawFolder))) ...
        && strcmpi(strtrim(char(string(RawFolder))), 'preflight')
    % The RawFolder slot carries the keyword; SaveFolder is the real folder.
    if nargin ~= 4 || numel(varargin) ~= 2
        error('Umitoolbox:ImagesClassification:InvalidPreflightCall', ...
            ['Use ImagesClassification(''preflight'', SaveFolder, parameters, ' ...
             'context).']);
    end
    classifiedFiles = localPreflight(SaveFolder, varargin{1}, varargin{2});
    return
end

p = inputParser;
p.FunctionName = mfilename;
addRequired(p, 'RawFolder', @isfolder);
addRequired(p, 'SaveFolder', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'BinningSpatial', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && any(x == allowedBinning));
addParameter(p, 'BinningTemp', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && any(x == allowedBinning));
addParameter(p, 'ArchiveOldData', true, ...
    @(x) isscalar(x) && (islogical(x) || ismember(x, [0 1])));
addParameter(p, 'b_SubROI', false, ...
    @(x) isscalar(x) && (islogical(x) || ismember(x, [0 1])));
addParameter(p, 'ApplyRig', true, ...
    @(x) isscalar(x) && (islogical(x) || ismember(x, [0 1])));
parse(p, RawFolder, SaveFolder, varargin{:});

RawFolder = char(string(p.Results.RawFolder));
SaveFolder = char(string(p.Results.SaveFolder));
BinningSpatial = p.Results.BinningSpatial;
BinningTemp = p.Results.BinningTemp;
archiveOldData = logical(p.Results.ArchiveOldData);
b_SubROI = logical(p.Results.b_SubROI);

if ~p.Results.ApplyRig
    % Calibration data into temporary folders: no ledger reads or writes.
    prepareFreshImport(SaveFolder, 'ArchiveOldData', archiveOldData, ...
        'Origin', 'ImagesClassification', 'RecordLedgerEvents', false);
    classifiedFiles = iClassifyRawBinaries(RawFolder, SaveFolder, ...
        BinningSpatial, BinningTemp, b_SubROI);
    return
end

% Rig information is recorded only in the folder rig ledger
% (UMITRigLedger.json), never in AcqInfos.mat. Everything rig-related is
% resolved and checked before classification touches SaveFolder.
ledgerOrigin = 'ImagesClassification';
rawInfo = ReadInfoFile(RawFolder);
isMultiCamera = isfield(rawInfo, 'MultiCam') && isscalar(rawInfo.MultiCam) && ...
    logical(rawInfo.MultiCam);
isReimport = UMITRigLedger.read(SaveFolder).exists; % throws for an invalid ledger
rigResolution = localNewRigResolution();

binding = [];
uncoregisteredReason = '';
if isMultiCamera
    [binding, activeResource, tformFile, tformPayload, uncoregisteredReason, ...
        rigResolution.cameraCoregistration.skipReason] = localResolveDualCameraRig();
end

% A re-import is a fresh import (confirmed or refused here, before any file
% is touched): derived artefacts are deleted and freshImport events reset
% every rig commitment and are logged in the project ledger when bound.
prepareFreshImport(SaveFolder, 'ArchiveOldData', archiveOldData, 'Origin', ledgerOrigin);

classifiedFiles = iClassifyRawBinaries(RawFolder, SaveFolder, ...
    BinningSpatial, BinningTemp, b_SubROI);
if ~iscell(classifiedFiles)
    classifiedFiles = {};
end
if ~isfile(fullfile(SaveFolder, 'AcqInfos.mat'))
    error('Umitoolbox:ImagesClassification:InvalidAcqInfos', ...
        'Classification did not produce AcqInfos.mat.');
end

if isMultiCamera
    disp('Dual Camera data found!')
    if ~isempty(binding)
        fprintf(['Applying camera coregistration "%s" (resource UUID %s, managed file ' ...
            '"%s") from Rig "%s" (%s, UUID %s).\n'], ...
            activeResource.displayName, activeResource.uuid, activeResource.fileName, ...
            binding.sourceRig.displayName, binding.sourceRig.rigID, binding.sourceRig.uuid);
        [status, warnmsg] = applyTform2Cams( ...
            SaveFolder, tformPayload.tform, tformPayload.tformInfo);
        if status
            disp('Done!')
            localBindCoregisteredFolder(binding);
            rigResolution.cameraCoregistration.status = 'applied';
            rigResolution.cameraCoregistration.wasApplied = true;
            rigResolution.cameraCoregistration.resourceUUID = activeResource.uuid;
            rigResolution.cameraCoregistration.displayName = activeResource.displayName;
            rigResolution.cameraCoregistration.fileName = activeResource.fileName;
            rigResolution.cameraCoregistration.managedFilePath = tformFile;
            rigResolution.cameraCoregistration.dataParamsRecorded = ...
                localRecordCoregistrationProvenance(binding, activeResource, tformFile, tformPayload);
        else
            rigResolution.cameraCoregistration.skipReason = 'applicationFailed';
            uncoregisteredReason = sprintf( ...
                'applying the camera-coregistration transform failed (%s)', warnmsg);
        end
    end
    if ~rigResolution.cameraCoregistration.wasApplied
        rigResolution.cameraCoregistration.status = 'skipped';
        localRecordUncoregisteredFolder(uncoregisteredReason);
    end
else
    rigResolution.cameraCoregistration.status = 'skipped';
    rigResolution.cameraCoregistration.skipReason = 'singleCameraAcquisition';
    % A first single-camera import records an explicit "no rig"; a
    % re-import keeps the existing binding (only the freshImport event above).
    if ~isReimport
        UMITRigLedger.writeNoRig(SaveFolder, 'Origin', ledgerOrigin);
    end
end
rigResolution = localSummarizeLedger(rigResolution);

% Classification has fully succeeded by this point (any failure above throws
% or asserts, aborting the function before reaching here). Ensure DataParams.mat
% exists and records the RawFolder actually used for this import, so dual-camera
% coregistration and other RawFolder-dependent features are available without a
% separate manual "Set Raw Folder" step. Best-effort: a failure here must not
% undo an otherwise-successful import.
try
    if ~isfile(fullfile(SaveFolder, 'DataParams.mat'))
        createDataParams(SaveFolder);
    end
    updateDataParam(SaveFolder, 'folders.RawFolder', RawFolder);
catch ME
    warning('Umitoolbox:ImagesClassification:dataParamsRawFolderFailed', ...
        'Import succeeded, but DataParams.mat RawFolder could not be recorded: %s', ME.message);
end

% Return SaveFolder-relative names so the manifest remains relocatable,
% consistent with funcTemplateFileManifest's convention.
classifiedFiles = unique(classifiedFiles, 'stable');

    function info = localPipelineInfo()
        info = PipelineManager.createPipelineInfo(mfilename, ...
            'Classify raw interlaced IOS binary data into channel .dat files.');
info = PipelineManager.setDocPage(info, 'documentation/userDocs/fcns/ImagesClassification.html');
        info.version = '1.0.0';
        info.freshSaveFolderRole = 'acquisition-initializer';
        info.supportsPreflight = true;

        info = PipelineManager.addInput(info, 'RawFolder', 'RawFolder', ...
            'Path to the folder containing the raw binary acquisition.', ...
            'kind', 'input', 'position', 1, 'callType', 'positional', 'isData', false);

        info = PipelineManager.addInput(info, 'SaveFolder', 'SaveFolder', ...
            'Path to the folder where processed channel files will be saved.', ...
            'kind', 'input', 'position', 2, 'callType', 'positional', 'isData', false);

        info = PipelineManager.addInput(info, 'BinningSpatial', 'parameter', ...
            'Spatial binning factor.', ...
            'kind', 'parameter', 'default', 1, 'allowed', allowedBinning, 'callType', 'namevalue');

        info = PipelineManager.addInput(info, 'BinningTemp', 'parameter', ...
            'Temporal binning factor.', ...
            'kind', 'parameter', 'default', 1, 'allowed', allowedBinning, 'callType', 'namevalue');

        info = PipelineManager.addInput(info, 'ArchiveOldData', 'parameter', ...
            ['When the SaveFolder already holds an import, a fresh import deletes every ' ...
             'artefact derived from the previous data and resets the rig commitments. ' ...
             'If true, the files it deletes are zipped first (bkp_<timestamp>.zip in the ' ...
             'SaveFolder); if false, they are deleted without a zip. Ignored for an ' ...
             'empty SaveFolder.'], ...
            'kind', 'parameter', 'default', true, 'allowed', [true false], ...
            'callType', 'namevalue', 'dataType', 'logical');

        info = PipelineManager.addOutput(info, 'classifiedFiles', 'ImageTimeSeries', 'file', ...
            'Generated file manifest saved in SaveFolder.', ...
            default_Output, 1, 'isData', true, 'saveFileName', '');

        info = PipelineManager.addOutput(info, 'rigResolution', 'UnknownDataType', 'data', ...
            ['Experiment rig-ledger summary after the import (ledgerState, rigUUID, rigID, ' ...
             'rigDisplayName, opticsHash, coregistrationHash, cameraCoregistration).'], ...
            '', 2, 'isData', false);
    end

    function T = localGetTransformMatrix(tform)
        %LOCALGETTRANSFORMMATRIX Return 3 x 3 transform matrix from a tform object.

        if isprop(tform, 'T')
            T = tform.T;
        elseif isprop(tform, 'A')
            T = tform.A;
        else
            T = tform;
        end
    end

    function result = localNewRigResolution()
        %LOCALNEWRIGRESOLUTION Create a stable caller-facing ledger summary.

        result = struct( ...
            'ledgerState', '', ...
            'rigUUID', '', ...
            'rigID', '', ...
            'rigDisplayName', '', ...
            'opticsHash', '', ...
            'coregistrationHash', '', ...
            'cameraCoregistration', struct( ...
                'status', 'pending', ...
                'wasApplied', false, ...
                'skipReason', '', ...
                'resourceUUID', '', ...
                'displayName', '', ...
                'fileName', '', ...
                'managedFilePath', '', ...
                'dataParamsRecorded', false));
    end

    function [rigBinding, resource, resourcePath, payload, reasonText, skipCode] = ...
            localResolveDualCameraRig()
        %LOCALRESOLVEDUALCAMERARIG Snapshot the Active Rig and its transform.
        %   An empty rigBinding means the data are imported without
        %   coregistration (no Active Rig, or no active transform). Several
        %   Active Rigs or an invalid active resource are errors.

        rigBinding = [];
        resource = [];
        resourcePath = '';
        payload = [];
        reasonText = '';
        skipCode = '';
        if UMITRigStore.validateLifecycle().activeCount == 0
            skipCode = 'noActiveRig';
            reasonText = 'no Rig is Active in the rig library';
            return
        end
        activeStore = UMITRigStore.getActiveRig();
        activeInfo = activeStore.getRigInfo();
        % getActiveCameraCoregistration returns empty when no pointer is
        % configured and throws for inconsistent pointers or missing managed
        % files; those errors must not be converted into a skip.
        try
            resource = activeStore.getActiveCameraCoregistration();
            if ~isempty(resource)
                resourcePath = activeStore.resolveResourcePath(resource.uuid);
                payload = localLoadCoregistrationResource(resourcePath);
            end
        catch ME
            coregError = MException( ...
                'Umitoolbox:ImagesClassification:InvalidActiveCameraCoregistration', ...
                ['The active camera-coregistration resource for Rig "%s" (%s) ' ...
                 'could not be validated: %s'], activeInfo.rigID, activeInfo.uuid, ME.message);
            coregError = addCause(coregError, ME);
            throw(coregError)
        end
        if isempty(resource)
            skipCode = 'noActiveResource';
            reasonText = sprintf(['the Active Rig "%s" (%s) has no active ' ...
                'camera-coregistration resource'], activeInfo.displayName, activeInfo.rigID);
            return
        end
        rigBinding = UMITRigLedger.bindingFromRig(activeStore);
    end

    function localBindCoregisteredFolder(rigBinding)
        %LOCALBINDCOREGISTEREDFOLDER Bind the folder and commit the transform.

        ledgerState = UMITRigLedger.read(SaveFolder).state;
        if ismember(ledgerState, {'Unknown', 'NoRig'})
            UMITRigLedger.bind(SaveFolder, rigBinding, 'Origin', ledgerOrigin);
        else
            % The freshImport event reset every commitment: no conflict.
            rebindConflict = UMITRigLedger.rebind(SaveFolder, rigBinding, 'Origin', ledgerOrigin);
            if rebindConflict.hasConflict
                error('Umitoolbox:ImagesClassification:RigConflict', ...
                    'The re-import created a rig conflict in "%s":\n%s', ...
                    SaveFolder, rebindConflict.message);
            end
        end
        UMITRigLedger.commit(SaveFolder, 'coregistration', rigBinding.coregistration.hash, ...
            'Origin', ledgerOrigin, 'FirstUsedBy', ledgerOrigin);
        fprintf(['Experiment rig ledger: bound to Rig "%s" (%s) and committed its camera ' ...
            'coregistration.\n'], rigBinding.sourceRig.displayName, rigBinding.sourceRig.rigID);
    end

    function localRecordUncoregisteredFolder(reasonText)
        %LOCALRECORDUNCOREGISTEREDFOLDER Ledger state for uncoregistered data.
        %   A new folder records "no rig"; a bound folder keeps its optics
        %   binding without a coregistration.

        ledgerState = UMITRigLedger.read(SaveFolder).state;
        switch ledgerState
            case 'Unknown'
                UMITRigLedger.writeNoRig(SaveFolder, 'Origin', ledgerOrigin);
                ledgerNote = 'an explicit "no rig"';
            case 'NoRig'
                ledgerNote = 'an explicit "no rig"';
            otherwise
                dropConflict = UMITRigLedger.dropCoregistrationBinding( ...
                    SaveFolder, 'Origin', ledgerOrigin);
                if dropConflict.hasConflict
                    error('Umitoolbox:ImagesClassification:RigConflict', ...
                        'The re-import created a rig conflict in "%s":\n%s', ...
                        SaveFolder, dropConflict.message);
                end
                ledgerNote = 'its existing optics binding, without a camera coregistration';
        end
        warning('Umitoolbox:ImagesClassification:ImportedWithoutCoregistration', ...
            ['Dual-camera data were imported into "%s" WITHOUT camera coregistration ' ...
            'because %s. The experiment rig ledger records %s. To coregister, set an ' ...
            'Active Rig with an active camera-coregistration resource in the Rig ' ...
            'Manager, then re-import the raw data.'], SaveFolder, reasonText, ledgerNote);
    end

    function recorded = localRecordCoregistrationProvenance(rigBinding, resource, resourcePath, payload)
        %LOCALRECORDCOREGISTRATIONPROVENANCE Record the application in
        %DataParams.mat. Best-effort: a failure here must not undo an
        %otherwise-successful coregistration.

        recorded = false;
        try
            if ~isfile(fullfile(SaveFolder, 'DataParams.mat'))
                createDataParams(SaveFolder);
            end

            DataParams = loadDataParams(SaveFolder);
            cc = DataParams.cameraCoregistration;

            cc.isCoregistered = true;
            cc.isReviewed = false;
            cc.tform = payload.tform;
            cc.resourceUUID = resource.uuid;
            cc.rigID = rigBinding.sourceRig.rigID;
            cc.method = 'ImagesClassification';
            cc.sourceFile = resourcePath;
            if isfield(payload.tformInfo, 'SavedOn')
                cc.sourceFileTimestamp = char(payload.tformInfo.SavedOn);
            else
                cc.sourceFileTimestamp = '';
            end
            cc.createdOn = char(datetime('now'));
            cc.source = SaveFolder;
            cc.appliedOn = char(datetime('now'));
            cc.appliedBy = 'ImagesClassification';
            cc.confirmationMode = 'automatic-import-application';
            cc.notes = ['Dual-camera coregistration automatically applied during ' ...
                'raw data import using the rig''s active camera coregistration.'];

            % getTformQCMetrics normalises the premultiply/postmultiply
            % convention, so the recorded metrics do not depend on which
            % transform class the saved resource happens to hold.
            tformQC = getTformQCMetrics(payload.tform);
            cc.transformType = tformQC.transformType;
            cc.qcMetrics.translationXY_px = tformQC.translationXY;
            cc.qcMetrics.rotationDeg = tformQC.rotationDeg;
            cc.qcMetrics.scaleXY = tformQC.scaleXY;
            cc.qcMetrics.determinant = tformQC.determinant;

            DataParams.cameraCoregistration = cc;
            DataParams.lastModified = datetime('now');

            saveDataParams(SaveFolder, DataParams);
            recorded = true;
        catch provenanceError
            warning('Umitoolbox:ImagesClassification:cameraCoregistrationDataParamsFailed', ...
                ['Coregistration succeeded, but DataParams.cameraCoregistration could not ' ...
                'be recorded: %s'], provenanceError.message);
        end
    end

    function result = localSummarizeLedger(result)
        %LOCALSUMMARIZELEDGER Copy the folder ledger state into the result.

        ledgerInfo = UMITRigLedger.read(SaveFolder);
        result.ledgerState = ledgerInfo.state;
        if ~isempty(ledgerInfo.binding)
            result.rigUUID = ledgerInfo.binding.sourceRig.uuid;
            result.rigID = ledgerInfo.binding.sourceRig.rigID;
            result.rigDisplayName = ledgerInfo.binding.sourceRig.displayName;
            result.opticsHash = ledgerInfo.binding.opticsHash;
            result.coregistrationHash = ledgerInfo.binding.coregistrationHash;
        end
    end

    function payload = localLoadCoregistrationResource(resourcePath)
        %LOCALLOADCOREGISTRATIONRESOURCE Validate the managed MAT payload.

        payload = load(resourcePath, '-mat');
        if ~isfield(payload, 'tform') || isempty(payload.tform)
            error('Umitoolbox:ImagesClassification:InvalidCoregistrationPayload', ...
                'Managed file must contain a nonempty variable named "tform".');
        end
        payload.tform = localNormalizeCoregistrationTransform(payload.tform);
        if ~isfield(payload, 'tformInfo')
            payload.tformInfo = struct();
        elseif ~isstruct(payload.tformInfo) || ~isscalar(payload.tformInfo)
            error('Umitoolbox:ImagesClassification:InvalidCoregistrationPayload', ...
                'Variable "tformInfo" must be a scalar struct when present.');
        end

        T = localGetTransformMatrix(payload.tform);
        if ~isnumeric(T) || ~isequal(size(T), [3 3]) || any(~isfinite(T), 'all')
            error('Umitoolbox:ImagesClassification:InvalidCoregistrationPayload', ...
                'The active camera-coregistration transform must have a finite 3-by-3 matrix.');
        end
    end

    function tform = localNormalizeCoregistrationTransform(tform)
        %LOCALNORMALIZECOREGISTRATIONTRANSFORM Convert supported transforms for legacy use.
        %   applyTform2Cams uses affine2d's postmultiply T convention. Newer
        %   MATLAB transform classes expose a premultiply A matrix, so that
        %   matrix must be transposed during conversion.

        if isa(tform, 'affine2d')
            return
        end

        if isnumeric(tform)
            if ~isequal(size(tform), [3 3]) || any(~isfinite(tform), 'all')
                error('Umitoolbox:ImagesClassification:InvalidCoregistrationPayload', ...
                    'A numeric camera-coregistration transform must be a finite 3-by-3 matrix.');
            end
            tform = affine2d(double(tform));
            return
        end

        modernTransformClasses = { ...
            'affinetform2d', 'simtform2d', 'rigidtform2d', 'transltform2d'};
        isModernTransform = any(cellfun( ...
            @(className) isa(tform, className), modernTransformClasses));
        if ~isModernTransform || ~isprop(tform, 'A')
            error('Umitoolbox:ImagesClassification:InvalidCoregistrationPayload', ...
                ['Variable "tform" must be affine2d, a supported modern 2-D ' ...
                 'affine transform, or a finite numeric 3-by-3 matrix.']);
        end

        matrix = double(tform.A);
        if ~isequal(size(matrix), [3 3]) || any(~isfinite(matrix), 'all')
            error('Umitoolbox:ImagesClassification:InvalidCoregistrationPayload', ...
                'The modern camera-coregistration transform must have a finite 3-by-3 A matrix.');
        end
        tform = affine2d(matrix.');
    end

end

function outFile = iClassifyRawBinaries(DataFolder, SaveFolder, BinningSpatial, BinningTemp, b_SubROI)
%ICLASSIFYRAWBINARIES Split interlaced raw binaries into channel .dat files.
%   Rig-independent classification. Writes one headered .dat file per
%   output channel and AcqInfos.mat in SaveFolder, and returns the
%   SaveFolder-relative .dat manifest. The caller has already reset a
%   previously imported SaveFolder (prepareFreshImport).

if ~isfolder(SaveFolder)
    mkdir(SaveFolder);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
outFile = {};
AcqInfoStream = ReadInfoFile(DataFolder);
rawFrameRateHz = AcqInfoStream.FrameRateHz;

if ~strcmp(DataFolder(end), filesep)
    DataFolder = strcat(DataFolder, filesep);
end
if ~strcmp(SaveFolder(end), filesep)
    SaveFolder = strcat(SaveFolder, filesep);
end

if ~isfield(AcqInfoStream, 'Camera_Model')
    warning('Umitoolbox:ImagesClassification:CameraModelMissing', ...
        ['info.txt has no "Camera Model" entry; assuming "D1024". The camera ' ...
         'model selects how dropped frames are detected and filled.']);
    AcqInfoStream.Camera_Model = 'D1024';
end
if ~exist(SaveFolder, 'dir')
    mkdir(SaveFolder)
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Data Format and Header Information:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
hWima = 5;
imgFilesList = dir([DataFolder 'img*.bin']);
if isempty(imgFilesList)
    error('No image binary files found! Classification aborted.')
end

% Validate camera-specific image file sequences. In dual-camera recordings,
% both img_*.bin and imgCam2_*.bin sequences are validated independently.
imgFilesListCam1 = dir([DataFolder 'img_*.bin']);
imgFilesListCam2 = dir([DataFolder 'imgCam2_*.bin']);

if isempty(imgFilesListCam1)
    error('Image binary files (img_xxxxx.bin) missing! Classification aborted.')
end
if AcqInfoStream.MultiCam && isempty(imgFilesListCam2)
    error('Camera #2 image binary files (imgCam2_xxxxx.bin) missing! Classification aborted.')
end

imgFileSet = {imgFilesListCam1};
if AcqInfoStream.MultiCam
    imgFileSet{end+1} = imgFilesListCam2;
end

for ii = 1:length(imgFileSet)
    thisImgFilesList = imgFileSet{ii};
    imgFileNames = sort({thisImgFilesList.name})';
    imgFileIndx = str2double(regexprep(imgFileNames, '^(img_|imgCam2_)|\.bin$', ''));
    if any(isnan(imgFileIndx)) || imgFileIndx(1) ~= 0 || any(diff(imgFileIndx) ~= 1)
        error('Image binary files missing! Classification aborted.')
    end
end

headerFiles = imgFilesListCam1;
header = memmapfile([DataFolder headerFiles(1).name], ...
    'Offset', 0, 'Format', {'int32', hWima, 'header'; 'uint64', 1, 'frame'}, 'repeat', 1);
nx = double(header.Data.header(2));
ny = double(header.Data.header(3));
frameFormat = {'uint64', 3, 'framej'; 'uint16', [double(nx), double(ny)], 'imgj'};
ImRes_XY = [nx, ny];
SizeImage = nx * ny * 2 + 3 * 8;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% SubROI
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if b_SubROI
    fprintf('Redefining Region Of Interest post-process:\n');
    ButtonName = questdlg('Would you like to use a pre-defined ROI?', ...
        'ROI', ...
        'Pre-defined', 'Draw', 'Cancel', 'Draw');
    switch ButtonName
        case 'Pre-defined'
            [filename, pathname] = uigetfile('*.mat', 'Select ROI file');
            if isequal(filename,0) || isequal(pathname,0)
                disp('User pressed cancel')
                Pos = [1 1 ImRes_XY(1) ImRes_XY(2)];
            else
                load([pathname filesep filename]); %#ok<LOAD>
            end
        case 'Draw'
            dat = memmapfile([DataFolder headerFiles(1).name], ...
                'Offset', hWima * 4 + 5 * SizeImage, ...
                'Format', frameFormat, 'repeat', 1);
            dat = rot90(fliplr(dat.Data.imgj));
            fig = figure('Name', 'Draw ROI', 'CloseRequestFcn', @closeFig);
            imagesc(dat);
            axis image;
            drawrectangle('Deletable', false, 'Tag', 'myRectangle');
            title('Close figure to confirm')
            waitfor(fig)
        case 'Cancel'
            disp('User pressed cancel')
            Pos = [1 1 ImRes_XY(1) ImRes_XY(2)];
    end

    LimX = [round(Pos(1)) round(Pos(1)+Pos(3)) - 1];
    LimY = [round(Pos(2)) round(Pos(2)+Pos(4)) - 1];
    save([SaveFolder 'ROI.mat'], 'Pos');
    clear Pos
else
    LimX = [1 ImRes_XY(1)];
    LimY = [1 ImRes_XY(2)];
end

Rx = round((LimX(2) - LimX(1) + 1) / BinningSpatial);
Ry = round((LimY(2) - LimY(1) + 1) / BinningSpatial);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% How many colors and in which order?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fprintf('Sorting images per channels.\n');
% The slot list and the cross-camera check are shared with the preflight
% (localBuildSlots), so the planned channels cannot drift from the import.
Colors = localBuildSlots(AcqInfoStream);
if AcqInfoStream.MultiCam
    fprintf('Camera #1.\n');
    imgFilesList = dir([DataFolder 'img_*.bin']);
    channelInfo1 = ChannelsSort(imgFilesList, localCameraSlots(Colors, 1));
    fprintf('Camera #1 Done.\n');

    fprintf('Camera #2.\n');
    imgFilesList = dir([DataFolder 'imgCam2_*.bin']);
    channelInfo2 = ChannelsSort(imgFilesList, localCameraSlots(Colors, 2));
    channelInfoByCam = {channelInfo1, channelInfo2};
    channelInfo = [channelInfo1, channelInfo2];
    fprintf('Camera #2 Done.\n');
else
    imgFilesList = dir([DataFolder 'img_*.bin']);
    channelInfo = ChannelsSort(imgFilesList, Colors);
    channelInfoByCam = {channelInfo};
    fprintf('Done.\n');
end

% Final output validation. The output contract is validated independently
% for each camera sequence.
for indCam = 1:length(channelInfoByCam)
    datLenList = [channelInfoByCam{indCam}.datLength];
    repeatCountList = [channelInfoByCam{indCam}.RepeatCount];
    baseLenList = datLenList ./ repeatCountList;
    assert(~(any(mod(baseLenList, 1) ~= 0) || ~isscalar(unique(baseLenList))), ...
        ['Channel classification failed final length validation for camera #' ...
        int2str(indCam) '. Expected datLength/RepeatCount to be equal ' ...
        'for all output channels from the same camera.']);
end

% AcqInfos.mat describes the raw acquisition: Width, Height, and
% FrameRateHz keep their info.txt values (.dat header Phase 7b). The
% imported data (frame size, length, rate, class) is described by each
% .dat header. Only the import settings and the channel manifest are added.
AcqInfoStream.BinningSpatial = BinningSpatial;
AcqInfoStream.BinningTemp = BinningTemp;

if isfield(AcqInfoStream, 'ImportedChannels')
    AcqInfoStream = rmfield(AcqInfoStream, 'ImportedChannels');
end

for ind = 1:numel(channelInfo)
    importedInfo = struct();
    importedInfo.DatFile = channelInfo(ind).datFile;
    importedInfo.Tag = channelInfo(ind).Tag;
    importedInfo.Color = channelInfo(ind).Color;
    importedInfo.Length = channelInfo(ind).datLength;
    importedInfo.FrameRateHz = channelInfo(ind).FrameRateHz;
    importedInfo.ExposureMsec = channelInfo(ind).ExposureMsec;
    if isempty(channelInfo(ind).CamIdx)
        importedInfo.CamIdx = 1;
    else
        importedInfo.CamIdx = channelInfo(ind).CamIdx;
    end
    AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, importedInfo, 'Overwrite', true);
end

saveMatAtomic([SaveFolder 'AcqInfos.mat'], 'AcqInfoStream', AcqInfoStream);
outFile = [outFile, {channelInfo.datFile}];

    function channelInfoOut = ChannelsSort(fList, colors)
        %CHANNELSSORT Split interleaved binary frames into grouped .dat files.

        % nSlots: every slot of this camera's cycle, blanks included (they
        % are triggered, so FrameRateHz counts them). nSaved: the slots whose
        % frame is stored in img_*.bin; the frame stack holds those only.
        nSlots = size(colors, 2);
        [OutputGroups, savedSlots] = localBuildOutputGroups(colors);
        nSaved = numel(savedSlots);

        % A repeated channel whose slots are not evenly spaced in the cycle
        % is saved with one uniform rate although its frames are unevenly
        % timed: warn that its timing may be compromised.
        for indG = 1:length(OutputGroups)
            if OutputGroups(indG).RepeatCount > 1
                localWarnUnevenRepeats(OutputGroups(indG), colors(savedSlots), ...
                    savedSlots, nSlots, ...
                    rawFrameRateHz * OutputGroups(indG).RepeatCount / (nSlots * BinningTemp));
            end
        end

        channelInfoOut = repmat(struct( ...
            'datFile', '', ...
            'datSize', [Ry, Rx], ...
            'datLength', 0, ...
            'Tag', '', ...
            'Color', '', ...
            'FrameRateHz', [], ...
            'ExposureMsec', [], ...
            'CamIdx', [], ...
            'RepeatCount', []), ...
            1, length(OutputGroups));
        % Headered channel files grow as chunks are sorted: each is created
        % (growable) at its first chunk and finalized after the length checks.
        slabs = cell(1, length(OutputGroups));
        % The map is a handle object, so the cleanup sees files created
        % later; on an error the started files stay marked incomplete.
        openSlabs = containers.Map('KeyType', 'double', 'ValueType', 'any');
        cleanupSlabs = onCleanup(@() iCloseSlabs(openSlabs));

        for indG = 1:length(OutputGroups)
            dTag = OutputGroups(indG).dTag;
            channelInfoOut(indG).datFile = dTag;
            channelInfoOut(indG).datSize = [Ry, Rx];
            channelInfoOut(indG).datLength = 0;
            channelInfoOut(indG).Tag = OutputGroups(indG).Tag;
            channelInfoOut(indG).Color = OutputGroups(indG).Color;
            channelInfoOut(indG).FrameRateHz = rawFrameRateHz * ...
                OutputGroups(indG).RepeatCount / (nSlots * BinningTemp);
            channelInfoOut(indG).ExposureMsec = OutputGroups(indG).Exposure;
            channelInfoOut(indG).CamIdx = OutputGroups(indG).CamIdx;
            channelInfoOut(indG).RepeatCount = OutputGroups(indG).RepeatCount;
            if exist([SaveFolder dTag], 'file')
                delete([SaveFolder dTag]);
            end
        end

        ImBinBuffer = cell(1, length(OutputGroups));
        ImWriteBuffer = cell(1, length(OutputGroups));
        datLengthList = zeros(1, length(OutputGroups));
        for indG = 1:length(OutputGroups)
            ImBinBuffer{indG} = [];
            ImWriteBuffer{indG} = [];
        end

        oIm = [];
        Cnt = 0;
        for indF = 1:size(fList,1)
            % A raw file holding no complete frame (e.g. header-only) cannot
            % be memory-mapped. As the last file it is tolerated (warn and
            % skip); earlier in the sequence it means lost data (error).
            if fList(indF).bytes < hWima * 4 + SizeImage
                if indF < size(fList,1)
                    error('Umitoolbox:ImagesClassification:emptyRawFile', ...
                        ['Raw file %s holds no complete frame (%d bytes) but is ' ...
                        'not the last file of the sequence. Classification aborted.'], ...
                        fList(indF).name, fList(indF).bytes);
                end
                fprintf('WARNING: skipping %s: no complete frame (%d bytes).\n', ...
                    fList(indF).name, fList(indF).bytes);
                continue
            end
            fprintf('Sorting %s.', fList(indF).name);
            data = memmapfile([DataFolder fList(indF).name], ...
                'Offset', hWima * 4, 'Format', frameFormat, 'repeat', inf);
            data = data.Data;
            hData = reshape([data.framej], 3, []);
            iData = reshape([data.imgj], ImRes_XY(1), ImRes_XY(2), []);
            iData = permute(iData, [2 1 3]);
            clear data;

            if contains(AcqInfoStream.Camera_Model, {'D1024', 'D1312'})
                SkipNFirst = sum(hData(1,:) == 0);
                MissingOffset = cumsum(hData(2,:));
                hData(1,:) = hData(1,:) + MissingOffset - hData(1,1) + 1;
                goodFrames = find(accumarray(hData(1, (SkipNFirst+1):end)',1) == 1)';
                ConseqFromLeft = [1 diff(goodFrames,1,2) == 1];
                ConseqFromRight = fliplr([true diff(fliplr(goodFrames),1,2) == -1]);
                goodFrames = goodFrames(ConseqFromLeft | ConseqFromRight);
                Images = zeros(ImRes_XY(2), ImRes_XY(1), (hData(1,end) - hData(1,1) + 1), 'uint16');
                [~, goodFramesInIData] = ismember(goodFrames(1,:), hData(1,:));
                Images(:,:,goodFrames) = iData(:,:,goodFramesInIData);
                iData = Images;
            elseif contains(AcqInfoStream.Camera_Model, 'BFLY')
                iNbF = hData(2,1) - Cnt;
                if (hData(2,end) - hData(2,1)) > 0
                    fprintf('\t WARNING: %d missing frames.', (hData(2,end) - hData(2,1)));
                    Cnt = Cnt + (hData(2,end) - hData(2,1));
                end
                Images = zeros(ImRes_XY(2), ImRes_XY(1), (hData(1,end) - hData(1,1) + 1 + iNbF), 'uint16');
                Images(:,:,(hData(1,:) - hData(1,1) + 1 + iNbF)) = iData;
                iData = Images;
                clear Images;
            elseif any(hData(2,:))
                fprintf('\t WARNING: %d missing frames.', sum(hData(2,:)));
                hData(1,:) = 1:size(hData,2);
                hData(1,:) = hData(1,:) + cumsum(hData(2,:));
                if hData(2,1) >= 1
                    iNbF = hData(2,1);
                else
                    iNbF = 0;
                end
                Images = zeros(ImRes_XY(2), ImRes_XY(1), (hData(1,end) - hData(1,1) + 1 + iNbF), 'uint16');
                Images(:,:,(hData(1,:) - hData(1,1) + 1 + iNbF)) = iData;
                iData = Images;
                clear Images;
            end

            iData = cat(3, oIm, iData);
            overflow = mod(size(iData,3), nSaved);
            if overflow > 0
                oIm = iData(:,:, size(iData,3) - (overflow:-1:1) + 1);
            else
                oIm = [];
            end
            Images = iData(:,:,1:(size(iData,3) - overflow));
            clear iData hData overflow;

            if isempty(Images)
                fprintf('\n');
                continue
            end
            Images = reshape(Images, ImRes_XY(2), ImRes_XY(1), nSaved, []);

            for indG = 1:length(OutputGroups)
                seqIdx = OutputGroups(indG).SeqIdx;
                Ims = Images(:, :, seqIdx, :);
                Ims = reshape(Ims, ImRes_XY(2), ImRes_XY(1), []);

                if b_SubROI
                    Ims = Ims(round(LimY(1)):round(LimY(2)), round(LimX(1)):round(LimX(2)), :);
                end

                if ~isempty(ImBinBuffer{indG})
                    Ims = cat(3, ImBinBuffer{indG}, Ims);
                end

                nFramesAll = size(Ims,3);
                nFullRaw = floor(nFramesAll / BinningTemp) * BinningTemp;

                if nFullRaw < nFramesAll
                    ImBinBuffer{indG} = Ims(:,:,nFullRaw+1:end);
                else
                    ImBinBuffer{indG} = [];
                end

                if nFullRaw == 0
                    continue
                end

                imgSum = squeeze(sum(sum(Ims,1),2));
                imgSum = imgSum(:)';
                if any(imgSum == 0)
                    idxGood = find(imgSum > 1);
                    if length(idxGood) > 1
                        nY = size(Ims,1);
                        nX = size(Ims,2);
                        Ims = interp1(idxGood, single(reshape(Ims(:,:,idxGood),[], length(idxGood)))', ...
                            1:size(Ims,3), 'linear', 'extrap');
                        Ims = reshape(Ims', nY, nX, []);
                    elseif length(idxGood) == 1
                        Ims = repmat(single(Ims(:,:,idxGood)), 1, 1, size(Ims,3));
                    end
                end

                Ims = Ims(:,:,1:nFullRaw);

                if BinningTemp > 1
                    Ims = imresize3(Ims, [size(Ims,1), size(Ims,2), ...
                        size(Ims,3) / BinningTemp], 'linear');
                end

                if BinningSpatial > 1
                    Ims = imresize(Ims, 1 / BinningSpatial);
                end

                if isempty(ImWriteBuffer{indG})
                    ImWriteBuffer{indG} = single(Ims);
                else
                    ImWriteBuffer{indG} = cat(3, ImWriteBuffer{indG}, single(Ims));
                end
            end
            clear Images;

            baseLenList = zeros(1, length(OutputGroups));
            for indG = 1:length(OutputGroups)
                if isempty(ImWriteBuffer{indG})
                    nBufferedFrames = 0;
                else
                    nBufferedFrames = size(ImWriteBuffer{indG},3);
                end
                baseLenList(indG) = floor((datLengthList(indG) + nBufferedFrames) / ...
                    OutputGroups(indG).RepeatCount);
            end
            targetBaseLen = min(baseLenList);
            currentBaseLenList = datLengthList ./ [OutputGroups.RepeatCount];
            assert(~(any(mod(currentBaseLenList, 1) ~= 0) || ...
                    ~isscalar(unique(currentBaseLenList))), ...
                'Internal length bookkeeping failed during channel sorting.');
            currentBaseLen = currentBaseLenList(1);

            if targetBaseLen > currentBaseLen
                for indG = 1:length(OutputGroups)
                    nFramesToWrite = (targetBaseLen - currentBaseLen) * ...
                        OutputGroups(indG).RepeatCount;
                    if nFramesToWrite > 0
                        block = ImWriteBuffer{indG}(:,:,1:nFramesToWrite);
                        if isempty(slabs{indG})
                            slabs{indG} = createChannelFile(indG, size(block, 1), size(block, 2));
                            openSlabs(indG) = slabs{indG};
                        end
                        slabs{indG} = spatialSlabIO('append', slabs{indG}, block);
                        clear block

                        if nFramesToWrite < size(ImWriteBuffer{indG},3)
                            ImWriteBuffer{indG} = ImWriteBuffer{indG}(:,:,nFramesToWrite+1:end);
                        else
                            ImWriteBuffer{indG} = [];
                        end
                        datLengthList(indG) = datLengthList(indG) + nFramesToWrite;
                        channelInfoOut(indG).datLength = datLengthList(indG);
                    end
                end
            end
            fprintf('\n');
        end

        for indG = 1:length(OutputGroups)
            if ~isempty(ImBinBuffer{indG})
                fprintf('Discarding %d unbinned overflow frame(s) from %s.\n', ...
                    size(ImBinBuffer{indG},3), OutputGroups(indG).Tag);
            end
            if ~isempty(ImWriteBuffer{indG})
                fprintf('Discarding %d ratio-overflow frame(s) from %s.\n', ...
                    size(ImWriteBuffer{indG},3), OutputGroups(indG).Tag);
            end
        end

        finalBaseLenList = datLengthList ./ [OutputGroups.RepeatCount];
        assert(~(any(mod(finalBaseLenList, 1) ~= 0) || ...
                ~isscalar(unique(finalBaseLenList))), ...
            ['Channel classification failed final length validation. ' ...
            'Expected datLength/RepeatCount to be equal for all output channels.']);

        for indG = 1:length(OutputGroups)
            if isempty(slabs{indG})
                error('Umitoolbox:ImagesClassification:NoFramesWritten', ...
                    'No frames were sorted into "%s".', OutputGroups(indG).dTag);
            end
        end
        for indG = 1:length(OutputGroups)
            spatialSlabIO('finalize', slabs{indG});
        end
        clear cleanupSlabs

        function h = createChannelFile(indGroup, nY, nX)
            % Growable Y-X-T single file carrying the channel's own rate,
            % exposure, and tag.
            hdr = datHeaderFromInfo(struct('dataClass', 'single', ...
                'dimNames', {{'Y', 'X', 'T'}}, 'dimSizes', [nY, nX, 1], ...
                'frameRateHz', channelInfoOut(indGroup).FrameRateHz, ...
                'exposureMsec', channelInfoOut(indGroup).ExposureMsec), ...
                OutputGroups(indGroup).Tag);
            h = spatialSlabIO('create', [SaveFolder OutputGroups(indGroup).dTag], hdr, ...
                'Growable', true);
        end
    end

    function closeFig(src,~)
        % CloseRequest function for drawing ROI.
        rectH = findobj(src, 'Tag', 'myRectangle');
        Pos = rectH.Position;
        delete(src)
    end
end

function iCloseSlabs(openSlabs)
%ICLOSESLABS Close channel files that are still open (closing twice is harmless).
handles = values(openSlabs);
for k = 1:numel(handles)
    spatialSlabIO('close', handles{k});
end
end

function localWarnUnevenRepeats(group, savedColors, savedSlots, nSlots, rateHz)
%LOCALWARNUNEVENREPEATS Warn when a repeated channel is not evenly spaced.
message = localUnevenRepeatsMessage(group, savedColors, savedSlots, nSlots, rateHz);
if ~isempty(message)
    warning('Umitoolbox:ImagesClassification:UnevenRepeatedChannel', '%s', message);
end
end

function message = localUnevenRepeatsMessage(group, savedColors, savedSlots, nSlots, rateHz)
%LOCALUNEVENREPEATSMESSAGE Warning text for an unevenly spaced repeated channel.
%   Empty when the channel is evenly spaced. The slots of a repeated channel
%   are evenly spaced when the gaps between consecutive repeats, wrapping
%   around the cycle, are all equal. Gaps are counted in slots of the whole
%   cycle, blank slots included (a blank takes camera time). Only the slot
%   positions are compared, not the individual slot durations.

message = '';
pos = savedSlots(group.SeqIdx);
gaps = diff([pos(:); pos(1) + nSlots]);
if all(gaps == gaps(1))
    return
end
camText = '';
if ~isempty(group.CamIdx)
    camText = sprintf(' on camera %d', group.CamIdx);
end
slotText = strjoin(arrayfun(@(id) sprintf('Illumination%d', id), ...
    [savedColors(group.SeqIdx).ID], 'UniformOutput', false), ', ');
message = sprintf( ...
    ['Repeated illumination channel "%s"%s is not evenly spaced in the ' ...
     'illumination cycle (%s; spacing %s of %d slots per cycle). "%s" holds ' ...
     'one uniform frame rate (%.4g Hz), so the true acquisition time of its ' ...
     'frames differs from it and timing may be compromised for analyses that ' ...
     'need precise timing (fast signals, event-locked averages, filters). ' ...
     'Spread the repeated slots evenly in the cycle (for example ' ...
     'Red-Green-Red-Green) to avoid this.'], ...
    group.Tag, camText, slotText, strjoin(compose('%d', gaps(:)'), '/'), ...
    nSlots, group.dTag, rateHz);
end

function Colors = localBuildSlots(AcqInfoStream)
%LOCALBUILDSLOTS Illumination slots of info.txt with their exposure, tag and blank flag.
%   Shared by the import and the preflight. For dual-camera data (MultiCam)
%   every slot also carries CamIdx and FrameIdx, and a channel repeated
%   across cameras is refused (each output tag maps to one .dat file name).
%   Repeats within one camera sequence are allowed. Blank slots write no
%   file and take no part in that check.

Tags = fieldnames(AcqInfoStream);
NbColors = sum(contains(Tags, 'Illumination'));
slotExposure = localSlotExposures(AcqInfoStream, NbColors);
isMultiCam = AcqInfoStream.MultiCam;
if isMultiCam
    Colors = struct('ID', {}, 'Color', {}, 'CamIdx', {}, 'FrameIdx', {}, 'Exposure', {}, ...
        'Tag', {}, 'IsBlank', {});
else
    Colors = struct('ID', {}, 'Color', {}, 'Exposure', {}, 'Tag', {}, 'IsBlank', {});
end
for indC = 1:NbColors
    entry = AcqInfoStream.(['Illumination' int2str(indC)]);
    Colors(indC).ID = indC;
    Colors(indC).Color = entry.Color;
    if isMultiCam
        Colors(indC).CamIdx = entry.CamIdx;
        Colors(indC).FrameIdx = entry.FrameIdx;
    end
    Colors(indC) = localFillSlot(Colors(indC), AcqInfoStream, slotExposure(indC));
end

if isMultiCam
    idxSaved = find(~[Colors.IsBlank]);
    TagList = {Colors(idxSaved).Tag};
    UniqueTags = unique(TagList, 'stable');
    for indT = 1:length(UniqueTags)
        idxTag = idxSaved(strcmp(TagList, UniqueTags{indT}));
        if length(unique([Colors(idxTag).CamIdx])) > 1
            error('Umitoolbox:ImagesClassification:RepeatedChannelAcrossCameras', '%s', ...
                ['Repeated illumination channel "' UniqueTags{indT} ...
                '" was detected across cameras. Repeated illuminations ' ...
                'are supported only within a single camera sequence.']);
        end
    end
end
end

function camColors = localCameraSlots(Colors, camIdx)
%LOCALCAMERASLOTS Slots of one camera, in frame order.
idx = find([Colors.CamIdx] == camIdx);
[~, order] = sort([Colors(idx).FrameIdx]);
camColors = Colors(idx(order));
end

function [OutputGroups, savedSlots] = localBuildOutputGroups(colors)
%LOCALBUILDOUTPUTGROUPS Group one camera's saved slots into output channels.
%   One group per output tag; a repeated tag merges into one group (one
%   .dat file). savedSlots are the indices of the non-blank slots.
%   SeqIdx are positions within savedSlots. Errors: a camera with only
%   blank slots (NoImagedIllumination) and a repeated channel whose slots
%   have different exposures (InconsistentRepeatedExposure).

savedSlots = find(~[colors.IsBlank]);
nSaved = numel(savedSlots);
if nSaved == 0
    error('Umitoolbox:ImagesClassification:NoImagedIllumination', ...
        ['No illumination with saved frames was found for this camera: ' ...
         'every slot of its cycle is blank.']);
end
OutputGroups = struct('Tag', {}, 'Color', {}, 'SeqIdx', {}, ...
    'RepeatCount', {}, 'Exposure', {}, 'dTag', {}, 'CamIdx', {});

for indSaved = 1:nSaved
    indSeq = savedSlots(indSaved);
    idxGroup = [];
    if ~isempty(OutputGroups)
        idxGroup = find(strcmp({OutputGroups.Tag}, colors(indSeq).Tag), 1, 'first');
    end

    if isempty(idxGroup)
        idxGroup = length(OutputGroups) + 1;
        OutputGroups(idxGroup).Tag = colors(indSeq).Tag;
        OutputGroups(idxGroup).Color = colors(indSeq).Color;
        OutputGroups(idxGroup).SeqIdx = indSaved;
        OutputGroups(idxGroup).RepeatCount = 1;
        OutputGroups(idxGroup).Exposure = colors(indSeq).Exposure;
        OutputGroups(idxGroup).dTag = [colors(indSeq).Tag '.dat'];
        if isfield(colors, 'CamIdx')
            OutputGroups(idxGroup).CamIdx = colors(indSeq).CamIdx;
        else
            OutputGroups(idxGroup).CamIdx = [];
        end
    else
        if colors(indSeq).Exposure ~= OutputGroups(idxGroup).Exposure
            firstSlot = colors(savedSlots(OutputGroups(idxGroup).SeqIdx(1)));
            error('Umitoolbox:ImagesClassification:InconsistentRepeatedExposure', ...
                ['Repeated illumination channel "%s" has inconsistent exposure ' ...
                 'values: Illumination%d = %g ms, Illumination%d = %g ms. All ' ...
                 'slots of a repeated channel are saved in one file (%s) with ' ...
                 'one exposure, so they must share the same exposure.'], ...
                colors(indSeq).Tag, firstSlot.ID, firstSlot.Exposure, ...
                colors(indSeq).ID, colors(indSeq).Exposure, ...
                OutputGroups(idxGroup).dTag);
        end
        OutputGroups(idxGroup).SeqIdx = [OutputGroups(idxGroup).SeqIdx indSaved];
        OutputGroups(idxGroup).RepeatCount = length(OutputGroups(idxGroup).SeqIdx);
    end
end
end

function plan = localPlanChannels(AcqInfoStream)
%LOCALPLANCHANNELS The .dat files an import of this info.txt will create.
%   Read-only and independent of the raw frames. plan.datFiles lists the
%   files in import order (camera 1, then camera 2); plan.cameras holds, per
%   camera, the slots, output groups, saved-slot indices and cycle length.
%   Raises the info.txt-level import errors.

Colors = localBuildSlots(AcqInfoStream);
if AcqInfoStream.MultiCam
    cameraColors = {localCameraSlots(Colors, 1), localCameraSlots(Colors, 2)};
else
    cameraColors = {Colors};
end

plan = struct('datFiles', {{}}, 'frameRateHz', AcqInfoStream.FrameRateHz, ...
    'cameras', struct('colors', {}, 'groups', {}, 'savedSlots', {}, 'nSlots', {}));
for indCam = 1:numel(cameraColors)
    [groups, savedSlots] = localBuildOutputGroups(cameraColors{indCam});
    plan.cameras(indCam) = struct('colors', cameraColors{indCam}, 'groups', groups, ...
        'savedSlots', savedSlots, 'nSlots', size(cameraColors{indCam}, 2));
    plan.datFiles = [plan.datFiles, {groups.dTag}];
end
end

function entry = localCachedPlan(rawFolder)
%LOCALCACHEDPLAN Channel plan of RawFolder/info.txt, cached by file date and size.
%   The result is a struct with stamp, plan and error (identifier and
%   message of the error thrown while reading or planning, else empty).
%   Failures are cached too, so repeated validation does not re-read a
%   broken file. "clear ImagesClassification" empties the cache.

persistent cache
if isempty(cache)
    cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
end
infoFile = fullfile(rawFolder, 'info.txt');
fileInfo = dir(infoFile);
stamp = [fileInfo(1).datenum, fileInfo(1).bytes];
if isKey(cache, infoFile)
    entry = cache(infoFile);
    if isequal(entry.stamp, stamp)
        return
    end
end
entry = struct('stamp', stamp, 'plan', [], 'error', []);
try
    entry.plan = localPlanChannels(ReadInfoFile(rawFolder));
catch exception
    entry.error = struct('identifier', exception.identifier, 'message', exception.message);
end
cache(infoFile) = entry;
end

function outcome = localPreflight(~, parameters, context)
%LOCALPREFLIGHT Check, before the run, that the channels the pipeline uses will exist.
%   See the "Preflight" paragraph of the help. SaveFolder is not used: only
%   RawFolder/info.txt is read.

outcome = struct('warnings', {{}});
if ~isstruct(context) || ~isscalar(context) || ~isfield(context, 'RawFolder')
    error('Umitoolbox:ImagesClassification:InvalidPreflightContext', ...
        'The preflight context must be a struct with a RawFolder field.');
end

rawFolder = strtrim(char(string(context.RawFolder)));
if isempty(rawFolder) || strcmpi(rawFolder, 'Missing')
    return      % PipelineManager already skips and reports this folder
end

if ~isfile(fullfile(rawFolder, 'info.txt'))
    outcome.warnings{end+1} = sprintf( ...
        ['Cannot check which channels this acquisition will produce: ' ...
         'info.txt was not found in "%s".'], rawFolder);
    return
end

entry = localCachedPlan(rawFolder);
if ~isempty(entry.error)
    if startsWith(entry.error.identifier, 'Umitoolbox:ImagesClassification:')
        error(entry.error.identifier, '%s', entry.error.message);
    end
    outcome.warnings{end+1} = sprintf( ...
        ['Cannot check which channels this acquisition will produce: ' ...
         'info.txt in "%s" could not be read (%s).'], rawFolder, entry.error.message);
    return
end
plan = entry.plan;
% Every import writes AcqInfos.mat besides the channel files.
outcome.producedFiles = [plan.datFiles, {'AcqInfos.mat'}];

% Import warnings that depend on info.txt only.
binningTemp = localPreflightParameter(parameters, 'BinningTemp', 1);
for indCam = 1:numel(plan.cameras)
    camera = plan.cameras(indCam);
    for indG = 1:numel(camera.groups)
        group = camera.groups(indG);
        if group.RepeatCount > 1
            message = localUnevenRepeatsMessage(group, camera.colors(camera.savedSlots), ...
                camera.savedSlots, camera.nSlots, ...
                plan.frameRateHz * group.RepeatCount / (camera.nSlots * binningTemp));
            if ~isempty(message)
                outcome.warnings{end+1} = message;
            end
        end
    end
end

% Channels the pipeline needs but the acquisition will not produce.
if ~isfield(context, 'ExpectedFiles') || isempty(context.ExpectedFiles)
    return
end
expected = context.ExpectedFiles;
items = {};
for k = 1:numel(expected)
    fileName = char(string(expected(k).file));
    if ~endsWith(fileName, '.dat', 'IgnoreCase', true) || ...
            any(strcmpi(fileName, plan.datFiles))
        continue
    end
    if isfield(expected, 'kind') && strcmp(char(string(expected(k).kind)), 'fileSource')
        items{end+1} = sprintf('%s (file source)', fileName); %#ok<AGROW>
    else
        items{end+1} = sprintf('%s (step "%s")', fileName, ...
            char(string(expected(k).consumer))); %#ok<AGROW>
    end
end
if ~isempty(items)
    error('Umitoolbox:ImagesClassification:ChannelNotProduced', ...
        ['This acquisition will produce %s, but the pipeline uses %s. ' ...
         'Choose another channel or remove the step that needs it.'], ...
        strjoin(plan.datFiles, ', '), strjoin(unique(items, 'stable'), ', '));
end
end

function value = localPreflightParameter(parameters, name, default)
%LOCALPREFLIGHTPARAMETER Value of a PipelineManager parameter struct entry, or the default.
value = default;
if isstruct(parameters) && isfield(parameters, 'name') && isfield(parameters, 'value')
    idx = find(strcmpi({parameters.name}, name), 1);
    if ~isempty(idx) && isnumeric(parameters(idx).value) && ...
            isscalar(parameters(idx).value) && isfinite(parameters(idx).value) && ...
            parameters(idx).value > 0
        value = double(parameters(idx).value);
    end
end
end

function slotExposure = localSlotExposures(AcqInfoStream, nSlots)
%LOCALSLOTEXPOSURES Per-slot exposure (ms) declared by info.txt, NaN if none.
%   Acquisitions from OiS200 V5.4.3 on write "ExposureN" for every
%   "IlluminationN"; ReadInfoFile stores it as IlluminationN.Exposure. It is
%   the exposure the slot was acquired with, so it replaces the general
%   ExposureMsec / ExposureFluoMsec / ExposureSpeckleMsec, which in advanced
%   illumination hold unrelated values. Legacy files carry no per-slot
%   exposure: every entry is NaN and the general fields apply (see
%   localResolveExposure).
%
%   The slots that save a frame (non-blank) must be all in one state: all
%   with a valid exposure, or none. A mix is a corrupt info.txt, not a
%   legacy one, and is refused instead of silently mixing two sources.
%   A blank slot saves no frame, so its exposure is not used.

slotExposure = nan(1, nSlots);
isSaved = false(1, nSlots);
isDeclared = false(1, nSlots);
for k = 1:nSlots
    entry = AcqInfoStream.(['Illumination' int2str(k)]);
    isSaved(k) = ~isBlankIllumination(entry.Color);
    if isfield(entry, 'Exposure') && ~isempty(entry.Exposure)
        isDeclared(k) = true;
        slotExposure(k) = double(entry.Exposure(1));
    end
end

declaredSaved = isDeclared(isSaved);
if ~any(declaredSaved)
    slotExposure(:) = NaN;      % legacy: general exposure fields apply
    return
end
if ~all(declaredSaved)
    missing = find(isSaved & ~isDeclared);
    error('Umitoolbox:ImagesClassification:IncompleteSlotExposure', ...
        ['info.txt gives an exposure for some illumination slots but not ' ...
         'for slot(s) %s. Per-slot exposures must be given for every ' ...
         'saved slot or for none (legacy file).'], mat2str(missing));
end
bad = find(isSaved & ~(isfinite(slotExposure) & slotExposure > 0));
if ~isempty(bad)
    error('Umitoolbox:ImagesClassification:InvalidSlotExposure', ...
        'info.txt gives an invalid exposure (not a positive number) for slot(s) %s.', ...
        mat2str(bad));
end
end

function slot = localFillSlot(slot, AcqInfoStream, slotExposure)
%LOCALFILLSLOT Resolve the exposure, output tag and blank flag of one slot.
%   A blank slot saves no frame, so it has no output tag and no exposure.
%   slotExposure is the slot's own exposure from info.txt (NaN for a legacy
%   file, which then takes the general exposure of its color family).

slot.IsBlank = isBlankIllumination(slot.Color);
if slot.IsBlank
    slot.Exposure = NaN;
    slot.Tag = '';
else
    if isnan(slotExposure)
        slot.Exposure = localResolveExposure(AcqInfoStream, slot.Color);
    else
        slot.Exposure = slotExposure;
    end
    slot.Tag = localGetChannelTag(slot.Color);
end
end

function exposure = localResolveExposure(AcqInfoStream, colorName)
%LOCALRESOLVEEXPOSURE Legacy exposure of a color, from the general fields.
%   Used only for info.txt files without per-slot exposures.

if contains(colorName, {'red','amber','green'}, 'IgnoreCase', true)
    exposure = AcqInfoStream.ExposureMsec;
elseif contains(colorName, {'speckle'}, 'IgnoreCase', true)
    if ~isfield(AcqInfoStream, 'ExposureSpeckleMsec')
        exposure = AcqInfoStream.ExposureMsec;
    else
        exposure = AcqInfoStream.ExposureSpeckleMsec;
    end
else
    if ~isfield(AcqInfoStream, 'ExposureFluoMsec')
        exposure = AcqInfoStream.ExposureMsec;
    else
        exposure = AcqInfoStream.ExposureFluoMsec;
    end
end
end

function tag = localGetChannelTag(colorName)
%LOCALGETCHANNELTAG Convert illumination color metadata to output tag.

if contains(colorName, 'red', 'IgnoreCase', true)
    tag = 'red';
elseif contains(colorName, 'green', 'IgnoreCase', true)
    tag = 'green';
elseif contains(colorName, 'amber', 'IgnoreCase', true)
    tag = 'yellow';
elseif contains(colorName, 'speckle', 'IgnoreCase', true)
    tag = 'speckle';
else
    waveTag = regexp(colorName, '[0-9]{3}', 'match');
    if ~isempty(waveTag)
        tag = ['fluo_' waveTag{:}];
    else
        tag = 'fluo';
    end
end
end

