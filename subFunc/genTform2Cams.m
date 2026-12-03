function [tform, tformInfo, warnmsg] = genTform2Cams(DataFolder, b_enhanceContrast, b_isFlipped)
% GENTFORM2CAMS performs coregistration of data from a 2-camera imaging system (LabeoTech).
% This function generates the geometric transformations (TFORM) necessary to align the
% data from the two cameras and produces registered images.
%
% Inputs:
%   - DataFolder (str): Full path to the folder containing .dat files from the 2-camera
%                     imaging system.
%   - b_enhanceContrast (logical): Set to TRUE to enhance image contrast before coregistration.
%   - b_isFlipped (logical): Set to TRUE if images from camera 2 are horizontally flipped.
%
% Outputs:
%   - tform (affine2d): The computed geometric transformation to align the images.
%   - tformInfo (struct): A structure containing the original and aligned images
%                     from camera 1 and camera 2, as well as the meta data
%                     necessary for alignment (by applyTform2Cams.m
%                     function).
%   - warnmsg (char): A warning message indicating the status of the operation.

tform = []; % Initialize the transformation matrix
tformInfo = struct(); % Initialize the structure with metadata
warnmsg = ''; % Initialize the warning message

% Get Acquisition info:
if ~exist(fullfile(DataFolder, 'AcqInfos.mat'),'file')
    % If the 'AcqInfos.mat' file doesn't exist, generate an error message:
    warnmsg = ['AcqInfos.mat file not found in "' DataFolder '". Run ImagesClassification and try again'];
    return;
end

Info = matfile(fullfile(DataFolder,'AcqInfos.mat'));
AcqInfo = Info.AcqInfoStream;
clear Info;

requiredBinningFields = {'Binning', 'BinningSpatial'};
hasRequiredBinning = isstruct(AcqInfo) && isscalar(AcqInfo) && ...
    all(isfield(AcqInfo, requiredBinningFields));
if hasRequiredBinning
    for iField = 1:numel(requiredBinningFields)
        binningValue = AcqInfo.(requiredBinningFields{iField});
        if ~(isnumeric(binningValue) && isscalar(binningValue) && ...
                isreal(binningValue) && isfinite(binningValue) && binningValue > 0)
            hasRequiredBinning = false;
            break
        end
    end
end
if ~hasRequiredBinning
    error('Umitoolbox:genTform2Cams:MissingBinningMetadata', ...
        ['AcqInfos.mat must contain positive scalar Binning (hardware) and ' ...
         'BinningSpatial (software classification) fields. The metadata ' ...
         'are legacy or incomplete. Re-import the original raw data with ' ...
         'the current data importer.']);
end

% Get list of channels for each camera:
if( AcqInfo.MultiCam )
    NbIllum = sum(cellfun(@(X) contains(X, 'Illumination'), fieldnames(AcqInfo)));
    Cam1List = {};
    Cam2List = {};
    for ind = 1:NbIllum
        idx = AcqInfo.("Illumination" + int2str(ind)).CamIdx;
        chan = lower(AcqInfo.("Illumination" + int2str(ind)).Color);
        % A blank slot saves no frame and has no channel file.
        if isBlankIllumination(chan)
            continue
        end
        % Manage Fluo Channel Name
        if contains(chan, 'fluo')
            tok= regexp(chan, '(\d+)\s*nm\b*', 'tokens');
            if ~isempty(tok)
                wavTag = tok{:}{:};
                chan = ['fluo_' wavTag];
            else
                chan = 'fluo';
            end
        end
        if( contains(chan, 'amber') )
            chan = 'yellow';
        end
        if( idx == 1 )
            Cam1List{end+1} = [chan '.dat'];%#ok
        else
            Cam2List{end+1} = [chan  '.dat'];%#ok
        end
    end
    clear NbIllum ind idx chan
    % A color repeated within one camera sequence has one Illumination entry
    % per slot but one .dat file: list each file once, or its image would be
    % counted several times in the camera's combined image.
    Cam1List = unique(Cam1List, 'stable');
    Cam2List = unique(Cam2List, 'stable');
else
    % If only one camera was used, print a message and exit:
    disp('Only one camera was used. No need to coregister images');
    return;
end

% Get data size from the first channel.
datInfo = loadMetaData(fullfile(DataFolder, Cam1List{1}));
frameSize = [datAxisSize(datInfo, 'Y'), datAxisSize(datInfo, 'X')];
cam1Img = zeros([length(Cam1List), frameSize], 'single');
cam2Img = zeros([length(Cam2List), frameSize], 'single');
clear datInfo

% Create a combined image from each camera to be used in the coregistration:
% Camera 1:
for ii = 1:length(Cam1List)
    dat = loadData(fullfile(DataFolder,Cam1List{ii}));
    dat = mean(dat,3);
    if mean(dat(:) > 1e3)
        dat = dat./mean(dat(:));
    else
        dat = zeros(size(dat));
    end
    cam1Img(ii,:,:) = dat;
end
cam1Img = squeeze(sum(cam1Img,1));

% Check if signals recorded on camera 1 are too low to perform coregistration.
if ( mean(cam1Img(:)) < 0.1 )
    warnmsg = 'Signals recorded on camera 1 are too low to perform coregistration.';
    return;
end

% Camera 2:
for ii = 1:length(Cam2List)
    dat = loadData(fullfile(DataFolder,Cam2List{ii}));
    dat = mean(dat,3);
    if mean(dat(:) > 1e3)
        dat = dat./mean(dat(:));
    else
        dat = zeros(size(dat));
    end
    cam2Img(ii,:,:) = dat;
end
clear dat

% Camera 2:
cam2Img = squeeze(sum(cam2Img,1));

% Check if signals recorded on camera 2 are too low to perform coregistration.
if ( mean(cam2Img(:)) < 0.1 )
    warnmsg = 'Signals recorded on camera 2 are too low to perform coregistration.';
    return;
end

% Normalize images:
cam1Img = (cam1Img - min(cam1Img(:)))./(max(cam1Img(:)) - min(cam1Img(:)));
cam2Img = (cam2Img - min(cam2Img(:)))./(max(cam2Img(:)) - min(cam2Img(:)));

if b_enhanceContrast
    % Enhance image contrast if enabled
    cam1Img = adapthisteq(cam1Img);
    cam2Img = adapthisteq(cam2Img);
end

initialTform = affine2d([1 0 0;0 1 0; 0 0 1]);
if b_isFlipped
    % If camera 2 image is flipped (mirrored) compared to camera 1 image, adjust the transformation.
    initialTform = affine2d( [-1.0 0 0; 0 1.0 0; size(cam2Img,1) 0 1]);
end

% Set coregistration parameters:
[opt, met] = imregconfig("multimodal");
opt.GrowthFactor = 1.05;
opt.Epsilon = 1.0e-8;
opt.InitialRadius = 1e-3;
opt.MaximumIterations = 500;

% Execute coregistration:
disp('Calculating geometric transformation matrix...')
tform = imregtform(cam2Img,cam1Img,'similarity',opt,met,'InitialTransformation',initialTform);
disp('Done!')

% Store registered images and metadata in structure:
tformInfo.RegisteredImages = {cam1Img, imwarp(cam2Img,tform,'OutputView',imref2d(size(cam1Img)))};
tformInfo.OriginalImages = {cam1Img, cam2Img};
% Store hardware and software binning independently. Their product is the
% effective spatial binning in the transform's pixel coordinate system.
tformInfo.Binning = AcqInfo.Binning;
tformInfo.BinningSpatial = AcqInfo.BinningSpatial;
% Instantiate default values for Rotation and offset:
tformInfo.Rotation = 0;
tformInfo.X_Offset = 0;
tformInfo.Y_Offset = 0;
fn = fieldnames(AcqInfo);
indfn = find(ismember(fn,{'Rotation','X_Offset','Y_Offset'}));
% Update rotation and offset fields from AcqInfos.mat:
for ii = 1:length(indfn)
    tformInfo.(fn{indfn(ii)}) = AcqInfo.(fn{indfn(ii)});   
end
end
