function out = ReadInfoFile(FolderPath)
% This function parses the "info.txt" file and saves the data to a
% structure.
% Inputs:
% FolderPath (char): Path to folder containing the "info.txt" file. If
% empty, the function reads the "info.txt" file in the current directory.
%
% Each "IlluminationN" line becomes the field out.IlluminationN with
% Color, ID and, for multi-camera files, CamIdx and FrameIdx. The slot's
% "ExposureN" line (ms) is stored as out.IlluminationN.Exposure. Legacy
% info.txt files (OiS200 before V5.4.3) have no "ExposureN" line, so that
% field is absent; their exposures are the general ExposureMsec,
% ExposureFluoMsec and ExposureSpeckleMsec fields.

% Force full path with current directory, otherwise the function "readcell"
% will read any info.txt file inside Matlab's path:
if isempty(FolderPath);FolderPath = pwd;end

% Read the info.txt file:
txt = readcell(fullfile(FolderPath, 'info.txt'), 'Delimiter', ':', 'NumHeaderLines',1,'DatetimeType','text');

% Rebuild strings that were split by the delimiter:
b_hasMissingVals = cellfun(@(x) isa(x,'missing'), txt);
if size(txt,2)>2
    for i = 1:size(txt,1)
        if all(~b_hasMissingVals(i,2:end))
            txt{i,2} = strjoin(cellfun(@num2str,txt(i,2:end), 'UniformOutput',false),': ');
        end
    end
end
% Check if an "Events" table exists in "info.txt" file:
hasEvntTable = find(strcmpi(txt(:,1), 'events description'));
if any(hasEvntTable)
    % Read table located beneath the string "Events Description:":
    evntTable = readcell(fullfile(FolderPath, 'info.txt'), 'Delimiter', '\t', 'NumHeaderLines',hasEvntTable+2);
end
% Remove Parameters with missing values:
txt(b_hasMissingVals(:,2),:) = [];
% Replace white spaces in Parameters column by underscores:
txt(:,1) = cellfun(@(x) strrep(x, ' ', '_'),txt(:,1), 'UniformOutput', false);
% Create structure from text:
out = struct();
slotExposure = struct();
bCamIndex = 0;
for i = 1:size(txt,1)
    Param = txt{i,1};
    Value = txt{i,2};
    % Parse "Illumination" string:
    if( startsWith(Param, 'Illumination') )
        % The entry number can have several digits (blank slots add
        % entries, so a cycle can reach 10 or more): parse it, do not cut
        % the name to a fixed length.
        illumTok = regexp(Param, '^Illumination(\d+)(CameraIdx|FrameIdx)?$', 'tokens', 'once');
        if ~isempty(illumTok)
            illumName = ['Illumination' illumTok{1}];
            if( strcmp(illumTok{2}, 'CameraIdx') )
                bCamIndex = 1;
                out.(illumName).CamIdx = Value;
            elseif( strcmp(illumTok{2}, 'FrameIdx') )
                out.(illumName).FrameIdx = Value;
                bCamIndex = 1;
            else
                out.(illumName).ID = str2double(illumTok{1});
                out.(illumName).Color = Value;
            end
        end
        continue
    end
    % Parse the per-slot "ExposureN" line (written by OiS200 acquisitions
    % from V5.4.3 on, never by legacy ones). It belongs to IlluminationN and
    % is attached below, once every Illumination entry exists.
    if startsWith(Param, 'Exposure')
        expTok = regexp(Param, '^Exposure(\d+)$', 'tokens', 'once');
        if ~isempty(expTok)
            slotExposure.(['Illumination' expTok{1}]) = iToDouble(Value);
            continue
        end
    end
    % Parse "Stimulation[1-2]" string:
%     if regexp(Param, 'Stimulation[1-2]')
    % Transform string with array of digits to num. array:
    if ischar(Value)
        if ( all(isstrprop(erase(Value, ' '), 'digit')) )
            Value = str2num(Value);%#ok. "str2double" would return NaN in this case.
        end
    end
    % Save parameter value to structure:
    out.(Param) = Value;
end
% Attach each slot's exposure (ms) to its Illumination entry. An ExposureN
% without a matching IlluminationN is kept as a plain field, never as a
% half-built Illumination entry.
slotNames = fieldnames(slotExposure);
for i = 1:numel(slotNames)
    if isfield(out, slotNames{i})
        out.(slotNames{i}).Exposure = slotExposure.(slotNames{i});
    else
        out.(['Exposure' slotNames{i}(length('Illumination')+1:end)]) = slotExposure.(slotNames{i});
    end
end
% Save MultiCam index:
if( bCamIndex )
    out.MultiCam = 1;
else
    out.MultiCam = 0;
end
% Save Events info:
if any(hasEvntTable)
    header = matlab.lang.makeValidName(evntTable(1,:)); % Create valid fieldnames for structure.
    for i = 2:size(evntTable,1) % Skip header
        for j = 1:size(evntTable,2)
            out.(['Stim' num2str(i-1)]).(header{j}) = evntTable{i,j};
        end
    end
end
end

function value = iToDouble(raw)
% Numeric value of an info.txt entry; NaN when it is not a number, so the
% importer can reject it instead of reading it as text.
if isnumeric(raw) && isscalar(raw)
    value = double(raw);
elseif ischar(raw) || isstring(raw)
    value = str2double(raw);
else
    value = NaN;
end
end
