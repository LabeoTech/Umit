function [outFile, rigResolution] = importFromTif(RawFolder, SaveFolder, varargin)
% IMPORTFROMTIF Import single-channel imaging data stored in TIFF format.
%
% This function reads TIFF files located in "RawFolder" and their
% associated metadata from "info.json". It concatenates multi-file image
% sequences, applies optional spatial and temporal binning, and saves the
% processed data as .dat files in "SaveFolder".
%
% Syntax:
%   outFile = importFromTif(RawFolder, SaveFolder)
%   outFile = importFromTif(RawFolder, SaveFolder, 'Name', Value, ...)
%   info    = importFromTif('pipelineInfo')
%
% Inputs:
%   RawFolder   - Path to the folder containing the raw TIFF files.
%   SaveFolder  - Path to the folder where processed .dat files will be
%                 saved.
%
% Name-Value parameters:
%   BinningSpatial - Spatial downsampling factor. Despite the name, this is
%                    resampling, not box binning: it calls IMRESIZE with the
%                    default bicubic kernel, matching ImagesClassification.
%                    Allowed values: 1, 2, 4, 8, 16, 32
%   BinningTemp    - Temporal downsampling factor. Despite the name, this is
%                    resampling, not box binning: it calls IMRESIZE3 with
%                    linear interpolation along T, matching
%                    ImagesClassification. It changes the noise
%                    characteristics differently from averaging BinningTemp
%                    consecutive frames.
%                    Allowed values: 1:8
%   ArchiveOldData - Archive the old data when the SaveFolder already holds
%                    an import (a fresh import): true zips the files to
%                    delete (bkp_<timestamp>.zip in the SaveFolder) before
%                    deleting them and importing; false deletes them
%                    without a zip. Ignored for an empty SaveFolder.
%                    Default: true
%
% Outputs:
%   outFile       - Cell array containing the names of the saved .dat files.
%   rigResolution - Struct with field ledgerState: the folder rig-ledger
%                   state after the import (see UMITRigLedger).
%
% Notes:
%   - This function creates data outputs as file-backed .dat files, so its
%     pipelineInfo output is declared with outputMode='file' and isData=true.
%   - Folder-level metadata are stored in "AcqInfos.mat" using GENACQINFO.
%     They describe the raw acquisition: Width, Height, FrameRateHz, and
%     ExposureMsec are the TIFF values before binning, with BinningSpatial
%     and BinningTemp. No Length is stored. The imported data (binned size,
%     frame rate / BinningTemp, exposure) is described by each .dat header.
%   - Per-file imported-channel metadata are stored in
%     AcqInfoStream.ImportedChannels.
%   - No rig is resolved. A folder without a rig ledger gets an explicit
%     "no rig" ledger (UMITRigLedger.json); an existing ledger is left
%     unchanged, and an invalid one is an error raised before any file is
%     written. AcqInfos.mat stores no rig information (legacy rigUUID/rigID
%     fields are dropped when the file is rewritten).
%   - All channels of a recording are imported in one call; they must have
%     identical raw dimensions, number of frames, and acquisition timing.
%   - Importing into a SaveFolder that already holds an import is a FRESH
%     IMPORT (prepareFreshImport, brief section 1.6; Bruno 2026-10-15: always,
%     also when adding channels): every artefact derived from the previous
%     data is deleted (planFreshImport), freshImport events are logged in the
%     rig ledger and, when bound, the project ledger, and the import starts
%     from an empty folder state. ArchiveOldData is the only decision
%     (true zips the deleted files first, false does not); the function
%     never prompts.

% -------------------------------------------------------------------------
% Shared declarations
% -------------------------------------------------------------------------
defaultOutput = {'fluo.dat', 'red.dat', 'green.dat', 'yellow.dat', 'speckle.dat'};
rigResolution = [];
allowedBinningSpatial = 2.^(0:5);
allowedBinningTemp = 1:8;

% -------------------------------------------------------------------------
% pipelineInfo query
% -------------------------------------------------------------------------
if nargin == 1 && (ischar(RawFolder) || (isstring(RawFolder) && isscalar(RawFolder))) ...
        && strcmpi(strtrim(char(string(RawFolder))), 'pipelineInfo')
    outFile = localGetPipelineInfo();
    return
end

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
p = inputParser;
addRequired(p, 'RawFolder', @isfolder);
addRequired(p, 'SaveFolder', @isfolder);
addParameter(p, 'BinningSpatial', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && any(x == allowedBinningSpatial));
addParameter(p, 'BinningTemp', 1, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && any(x == allowedBinningTemp));
addParameter(p, 'ArchiveOldData', true, ...
    @(x) isscalar(x) && (islogical(x) || ismember(x, [0 1])));
parse(p, RawFolder, SaveFolder, varargin{:});

RawFolder = p.Results.RawFolder;
SaveFolder = p.Results.SaveFolder;
BinningSpatial = p.Results.BinningSpatial;
BinningTemp = p.Results.BinningTemp;
archiveOldData = logical(p.Results.ArchiveOldData);

clear p

outFile = {};

% -------------------------------------------------------------------------
% Read and validate info.json
% -------------------------------------------------------------------------
infoPath = fullfile(RawFolder, 'info.json');
assert(isfile(infoPath), ...
    'Failed to import TIFF file(s). The "info.json" file is missing in "%s"!', RawFolder);

tif_metadata = jsondecode(fileread(infoPath));

assert(isfield(tif_metadata, 'Tiffiles'), ...
    'Failed to import TIFF file(s). The "info.json" file does not contain the "Tiffiles" field.');

if isstruct(tif_metadata.Tiffiles)
    tif_metadata.Tiffiles = num2cell(tif_metadata.Tiffiles);
end

assert(iscell(tif_metadata.Tiffiles) && ~isempty(tif_metadata.Tiffiles), ...
    'Missing information about TIFF files. Please check info.json and try again.');

% -------------------------------------------------------------------------
% Fresh import: an invalid rig ledger is an error, then a SaveFolder that
% already holds an import is reset (or the import refused) before any file
% of the new import is written.
% -------------------------------------------------------------------------
UMITRigLedger.read(SaveFolder);
prepareFreshImport(SaveFolder, 'ArchiveOldData', archiveOldData, 'Origin', 'importFromTif');

% -------------------------------------------------------------------------
% Prepare folder-level AcqInfoStream
% -------------------------------------------------------------------------
acqInfoPath = fullfile(SaveFolder, 'AcqInfos.mat');
AcqInfoStream = [];

if isfile(acqInfoPath)
    tmp = load(acqInfoPath);

    if isfield(tmp, 'AcqInfoStream')
        AcqInfoStream = tmp.AcqInfoStream;
    elseif isfield(tmp, 'AcqInfos')
        AcqInfoStream = tmp.AcqInfos;
    else
        fn = fieldnames(tmp);
        assert(~isempty(fn), ...
            'The existing "AcqInfos.mat" file in "%s" does not contain any variables.', SaveFolder);
        AcqInfoStream = tmp.(fn{1});
    end

    assert(isstruct(AcqInfoStream) && isscalar(AcqInfoStream), ...
        'The existing "AcqInfos.mat" file in "%s" does not contain a valid acquisition-info structure.', SaveFolder);
end

% No rig is resolved: TIFF imports record an explicit "no rig" in the folder
% rig ledger (only when the folder has no ledger yet).

extraInfo = rmfield(tif_metadata, 'Tiffiles');
coreFields = intersect(fieldnames(extraInfo), {'Width','Height','Length','FrameRateHz','ExposureMsec'});
if ~isempty(coreFields)
    extraInfo = rmfield(extraInfo, coreFields);
end
extraInfo.BinningSpatial = BinningSpatial;
extraInfo.BinningTemp = BinningTemp;
rawFrameCount = [];

% -------------------------------------------------------------------------
% Import each TIFF channel/sequence
% -------------------------------------------------------------------------
for ii = 1:numel(tif_metadata.Tiffiles)
    tifEntry = tif_metadata.Tiffiles{ii};

    assert(isstruct(tifEntry), ...
        'Invalid TIFF entry found in "info.json". Each Tiffiles entry must be a structure.');
    assert(isfield(tifEntry, 'filename') && ~isempty(tifEntry.filename), ...
        'Invalid TIFF entry found in "info.json". Missing field "filename".');
    assert(isfield(tifEntry, 'FrameRateHz') && ~isempty(tifEntry.FrameRateHz), ...
        'Invalid TIFF entry found in "info.json". Missing field "FrameRateHz" for "%s".', ...
        char(string(tifEntry.filename)));
    assert(isfield(tifEntry, 'ExposureMsec') && ~isempty(tifEntry.ExposureMsec), ...
        'Invalid TIFF entry found in "info.json". Missing field "ExposureMsec" for "%s".', ...
        char(string(tifEntry.filename)));
    assert(isfield(tifEntry, 'IlluminationColor') && ~isempty(tifEntry.IlluminationColor), ...
        'Invalid TIFF entry found in "info.json". Missing field "IlluminationColor" for "%s".', ...
        char(string(tifEntry.filename)));

    % Resolve TIFF sequence
    tif_list = getTIFlist(RawFolder, tifEntry.filename);
    if isempty(tif_list)
        error('Data import failed. No TIFF file found with name "%s" in folder "%s".', ...
            char(string(tifEntry.filename)), RawFolder);
    end

    % Read TIFF metadata from all files in the sequence
    tif_info = cellfun(@(x) imfinfo(fullfile(RawFolder, x)), tif_list, 'UniformOutput', false);

    % Read first frame to determine data class and dimensions
    firstFrame = imread(tif_info{1}(1).Filename, 'Info', tif_info{1}(1));
    totalFrames = sum(cellfun(@numel, tif_info));
    rawSize = [size(firstFrame,1), size(firstFrame,2), totalFrames];
    data = zeros([size(firstFrame,1), size(firstFrame,2), totalFrames], class(firstFrame));

    % Import full sequence
    w = waitbar(0, 'Importing frames from TIFF files...', 'Name', 'importFromTif');
    try
        cnt = 1;
        for jj = 1:numel(tif_list)
            this_tif_info = tif_info{jj};

            for kk = 1:numel(this_tif_info)
                data(:,:,cnt) = imread(this_tif_info(1).Filename, 'Info', this_tif_info(kk));

                waitbar( ...
                    ((jj - 1) + (kk / numel(this_tif_info))) / numel(tif_list), ...
                    w, ...
                    sprintf('Importing frames from file "%s"...', tif_list{jj}));

                cnt = cnt + 1;
            end
        end

        if isgraphics(w)
            close(w);
        end
    catch ME
        if isgraphics(w)
            close(w);
        end
        rethrow(ME)
    end

    % Force imported data to single precision
    data = single(data);

    % Temporal binning
    frameRateHz = tifEntry.FrameRateHz;
    if BinningTemp > 1
        assert(mod(size(data,3), BinningTemp) == 0, ...
            ['Temporal binning failed for "%s". The number of frames (%d) must be ' ...
             'divisible by BinningTemp (%d).'], ...
            char(string(tifEntry.filename)), size(data,3), BinningTemp);

        newLength = size(data,3) / BinningTemp;
        data = imresize3(data, [size(data,1), size(data,2), newLength], 'linear');
        frameRateHz = frameRateHz / BinningTemp;
    end

    % Spatial binning
    if BinningSpatial > 1
        data = imresize(data, 1 / BinningSpatial);
    end

    data = single(data);

    % Candidate AcqInfoStream for this TIFF sequence. AcqInfos.mat holds the
    % raw (pre-binning) acquisition values and no Length; the .dat header
    % describes the imported data (.dat header Phase 7b).
    thisAcqInfo = genAcqInfo( ...
        rawSize(2), ...
        rawSize(1), ...
        [], ...
        tifEntry.FrameRateHz, ...
        tifEntry.ExposureMsec, ...
        extraInfo);

    % All sequences of one import share the raw frame count (kept in memory).
    if isempty(rawFrameCount)
        rawFrameCount = rawSize(3);
    end
    assert(rawSize(3) == rawFrameCount, ...
        ['Imported TIFF files in "%s" do not share the same number of frames. ' ...
         'All generated .dat files within a SaveFolder must have identical Width, Height, ' ...
         'number of frames, FrameRateHz, and ExposureMsec.'], SaveFolder);

    if isempty(AcqInfoStream)
        AcqInfoStream = thisAcqInfo;
    else
        assert(isfield(AcqInfoStream, 'Width') && isfield(AcqInfoStream, 'Height') && ...
               isfield(AcqInfoStream, 'FrameRateHz') && isfield(AcqInfoStream, 'ExposureMsec'), ...
            ['The existing "AcqInfos.mat" file in "%s" does not contain the required ' ...
             'fields Width, Height, FrameRateHz, and ExposureMsec.'], SaveFolder);

        % Compare the raw fields, and the binning when the file holds it.
        sameBinning = (~isfield(AcqInfoStream, 'BinningSpatial') || ...
                       isequal(AcqInfoStream.BinningSpatial, BinningSpatial)) && ...
                      (~isfield(AcqInfoStream, 'BinningTemp') || ...
                       isequal(AcqInfoStream.BinningTemp, BinningTemp));
        assert(isequal(AcqInfoStream.Width, thisAcqInfo.Width) && ...
               isequal(AcqInfoStream.Height, thisAcqInfo.Height) && ...
               isequal(AcqInfoStream.FrameRateHz, thisAcqInfo.FrameRateHz) && ...
               isequal(AcqInfoStream.ExposureMsec, thisAcqInfo.ExposureMsec) && ...
               sameBinning, ...
            ['Imported TIFF files in "%s" do not share the same dimensions, acquisition timing, ' ...
             'and binning. All generated .dat files within a SaveFolder must have identical raw ' ...
             'Width, Height, FrameRateHz, and ExposureMsec, and the same BinningSpatial and ' ...
             'BinningTemp.'], SaveFolder);
    end

    % Save data to .dat file
    channelTag = localNormalizeImportedTag(tifEntry.IlluminationColor);
    datFileName = [channelTag '.dat'];
    datFilePath = fullfile(SaveFolder, datFileName);

    % Headered channel file with the entry's own rate, exposure, and tag.
    % Sizes are explicit so a single-frame sequence is still Y-X-T.
    hdr = datHeaderFromInfo(struct('dataClass', 'single', ...
        'dimNames', {{'Y', 'X', 'T'}}, ...
        'dimSizes', [size(data, 1), size(data, 2), size(data, 3)], ...
        'frameRateHz', frameRateHz, 'exposureMsec', double(tifEntry.ExposureMsec)), ...
        channelTag);
    slabOut = spatialSlabIO('create', datFilePath, hdr);
    c = onCleanup(@() spatialSlabIO('close', slabOut));
    spatialSlabIO('write', slabOut, 1:size(data, 2), data);
    spatialSlabIO('finalize', slabOut);

    clear c

    importedInfo = struct();
    importedInfo.DatFile = datFileName;
    importedInfo.Tag = channelTag;
    importedInfo.Color = char(string(tifEntry.IlluminationColor));
    importedInfo.Length = size(data,3);
    importedInfo.FrameRateHz = frameRateHz;
    importedInfo.ExposureMsec = tifEntry.ExposureMsec;
    if isfield(tifEntry, 'CamIdx') && ~isempty(tifEntry.CamIdx)
        importedInfo.CamIdx = tifEntry.CamIdx;
    else
        importedInfo.CamIdx = 1;
    end
    AcqInfoStream = appendImportedChannelInfo(AcqInfoStream, importedInfo, 'Overwrite', true);

    outFile = [outFile, {datFileName}]; %#ok<AGROW>
end

% -------------------------------------------------------------------------
% Save folder-level acquisition metadata
% -------------------------------------------------------------------------
% AcqInfos.mat no longer stores rig information; stale legacy fields are
% dropped when the file is rewritten.
legacyRigFields = intersect(fieldnames(AcqInfoStream), {'rigUUID', 'rigID'});
if ~isempty(legacyRigFields)
    AcqInfoStream = rmfield(AcqInfoStream, legacyRigFields);
end
saveMatAtomic(acqInfoPath, 'AcqInfoStream', AcqInfoStream);

if ~UMITRigLedger.exists(SaveFolder)
    UMITRigLedger.writeNoRig(SaveFolder, 'Origin', 'importFromTif');
end
rigResolution = struct('ledgerState', UMITRigLedger.read(SaveFolder).state);

% Import has fully succeeded by this point (any failure above asserts/errors,
% aborting the function before reaching here). Ensure DataParams.mat exists
% and records the RawFolder actually used for this import. Best-effort: a
% failure here must not undo an otherwise-successful import.
try
    if ~isfile(fullfile(SaveFolder, 'DataParams.mat'))
        createDataParams(SaveFolder);
    end
    updateDataParam(SaveFolder, 'folders.RawFolder', RawFolder);
catch ME
    warning('Umitoolbox:importFromTif:dataParamsRawFolderFailed', ...
        'Import succeeded, but DataParams.mat RawFolder could not be recorded: %s', ME.message);
end

disp('Finished importFromTif.')

% -------------------------------------------------------------------------
% Local pipelineInfo factory
% -------------------------------------------------------------------------
function info = localGetPipelineInfo()

    info = PipelineManager.createPipelineInfo( ...
        mfilename, ...
        'Import single-channel imaging data stored in TIFF format.');
info = PipelineManager.setDocPage(info, 'documentation/userDocs/fcns/importFromTif.html');
    info.freshSaveFolderRole = 'acquisition-initializer';

    info = PipelineManager.addInput( ...
        info, ...
        'RawFolder', ...
        'RawFolder', ...
        'Path to the folder containing the raw TIFF files.', ...
        'kind', 'input', ...
        'position', 1, ...
        'callType', 'positional', ...
        'isData', false);

    info = PipelineManager.addInput( ...
        info, ...
        'SaveFolder', ...
        'SaveFolder', ...
        'Path to the folder where processed .dat files will be saved.', ...
        'kind', 'input', ...
        'position', 2, ...
        'callType', 'positional', ...
        'isData', false);

    info = PipelineManager.addInput( ...
        info, ...
        'BinningSpatial', ...
        'parameter', ...
        'Spatial downsampling factor.', ...
        'kind', 'parameter', ...
        'default', 1, ...
        'allowed', allowedBinningSpatial, ...
        'callType', 'namevalue');

    info = PipelineManager.addInput( ...
        info, ...
        'BinningTemp', ...
        'parameter', ...
        'Temporal downsampling factor.', ...
        'kind', 'parameter', ...
        'default', 1, ...
        'allowed', allowedBinningTemp, ...
        'callType', 'namevalue');

    info = PipelineManager.addInput( ...
        info, ...
        'ArchiveOldData', ...
        'parameter', ...
        ['When the SaveFolder already holds an import, a fresh import deletes every ' ...
         'artefact derived from the previous data and resets the rig commitments. ' ...
         'If true, the files it deletes are zipped first (bkp_<timestamp>.zip in the ' ...
         'SaveFolder); if false, they are deleted without a zip. Ignored for an ' ...
         'empty SaveFolder.'], ...
        'kind', 'parameter', ...
        'default', true, ...
        'allowed', [true false], ...
        'callType', 'namevalue', ...
        'dataType', 'logical');

    info = PipelineManager.addOutput( ...
        info, ...
        'outFile', ...
        'ImageTimeSeries', ...
        'file', ...
        'Imported TIFF data file(s) saved in SaveFolder.', ...
        defaultOutput, ...
        1, ...
        'isData', true, ...
        'saveFileName', '');

    info = PipelineManager.addOutput( ...
        info, ...
        'rigResolution', ...
        'UnknownDataType', ...
        'data', ...
        'Experiment rig-ledger state after the import (ledgerState).', ...
        '', ...
        2, ...
        'isData', false);
end

end

% -------------------------------------------------------------------------
% Local function
% -------------------------------------------------------------------------
function tifNames = getTIFlist(folder, filename)
% GETTIFLIST Retrieve the ordered list of TIFF files forming an image sequence.
%
% This function searches for TIFF files that follow a common naming pattern
% where the base filename may be followed by a numeric suffix with or
% without a separator ("_" or "-").
%
% Inputs:
%   folder   - Path to the folder containing the TIFF files.
%   filename - Name of the primary TIFF file used to infer the sequence.
%
% Output:
%   tifNames - Cell array of ordered TIFF filenames that form the sequence.
%              Returns {} if no matching files are found.

filename = convertStringsToChars(filename);

% ".tif" and ".tiff" are the same format; both extensions are accepted, both
% for the named file and for the files of a numbered sequence.
if ~endsWith(filename, {'.tif', '.tiff'}, 'IgnoreCase', true)
    filename = [filename '.tif'];
end

tok = regexp(filename, '^(.*?)([-_]\d+)?\.tiff?$', 'tokens', 'once', 'ignorecase');
assert(~isempty(tok), ...
    'Invalid TIFF filename "%s". Expected a .tif or .tiff file name.', filename);

prefix = tok{1};
prefixEsc = regexptranslate('escape', prefix);

% Look for data stored in multiple files. The extension is filtered here
% rather than in the dir pattern, so ".tif" and ".tiff" files are both found
% exactly once (a "*.tif" pattern also matches ".tiff" on some file systems).
tifList = dir(fullfile(folder, [prefix '*']));
tifList = tifList(~[tifList.isdir]);
tifList = tifList(~cellfun(@isempty, regexp({tifList.name}, '\.tiff?$', 'once', 'ignorecase')));

if isscalar(tifList) && strcmpi(tifList.name, filename)
    tifNames = {tifList.name};
    return
elseif numel(tifList) > 1
    tifNames = {tifList.name};
    fprintf('Found sequence of files (N = %d) with prefix "%s"\nProcessing...\n', ...
        numel(tifNames), prefix);

    expr = ['^' prefixEsc '[-_]?(\d+)\.tiff?$'];
    suffixes = regexp(tifNames, expr, 'tokens', 'once', 'ignorecase');
    idx = ~cellfun(@isempty, suffixes);

    % The unnumbered base file ("img.tif" alongside "img_1.tif", "img_2.tif")
    % carries the first frames of the sequence but matches no numeric
    % pattern. Treating it as index 0 keeps it in the import; matching on the
    % numeric pattern alone would silently drop its frames.
    baseIdx = strcmpi(tifNames, [prefix '.tif']) | strcmpi(tifNames, [prefix '.tiff']);

    if ~any(idx) && any(baseIdx)
        % Similar files exist but do not belong to a numeric sequence.
        tifNames = {filename};
        return
    end

    seqNames = tifNames(idx);
    seqOrder = cellfun(@(t) str2double(t{1}), suffixes(idx));

    if any(baseIdx)
        seqNames = [tifNames(baseIdx), seqNames];
        seqOrder = [0, seqOrder];
    end

    [~, fileOrd] = sort(seqOrder);
    tifNames = seqNames(fileOrd);
else
    tifNames = {};
end

end

function tag = localNormalizeImportedTag(colorName)
%LOCALNORMALIZEIMPORTEDTAG Normalize an imported channel color to a short tag.

tag = lower(char(string(colorName)));
tag = strrep(tag, ' ', '_');
if strcmpi(tag, 'amber')
    tag = 'yellow';
end

end
