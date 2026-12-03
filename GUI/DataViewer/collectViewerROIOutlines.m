function [outlines, colors] = collectViewerROIOutlines(roiList)
%COLLECTVIEWERROIOUTLINES Closed outline polygons of the visible ROIs.
%
%   [outlines, colors] = collectViewerROIOutlines(roiList)
%
%   roiList is DataViewer's ROIList struct array: each element has a logical
%   [Y X] mask, optionally a color ([r g b]) and runtime.visible. Hidden ROIs
%   are skipped (a missing visible flag counts as visible).
%
%   outlines is a cell array of [nPts x 2] [x y] polygons in pixel units (the
%   outer boundary of every connected region of every visible ROI; holes are
%   not outlined), colors an [nPolygon x 3] matrix with the ROI color repeated
%   per polygon. The mask is traced on a 4x finer grid, so the outline follows
%   the pixel edges (within an eighth of a pixel) with square corners.

    outlines = {};
    colors = zeros(0, 3);
    if isempty(roiList)
        return
    end

    factor = 4;
    for iRoi = 1:numel(roiList)
        roi = roiList(iRoi);
        if isfield(roi, 'runtime') && isstruct(roi.runtime) && ...
                isfield(roi.runtime, 'visible') && ~isempty(roi.runtime.visible) && ...
                ~logical(roi.runtime.visible)
            continue
        end
        if ~isfield(roi, 'mask') || isempty(roi.mask) || ~any(roi.mask(:))
            continue
        end
        color = [1 0 0];
        if isfield(roi, 'color') && numel(roi.color) == 3
            color = double(roi.color(:).');
        end

        fine = repelem(logical(roi.mask), factor, factor);
        boundaries = bwboundaries(fine, 8, 'noholes');
        for iBoundary = 1:numel(boundaries)
            b = boundaries{iBoundary};
            x = (b(:, 2) - 0.5) / factor + 0.5;
            y = (b(:, 1) - 0.5) / factor + 0.5;
            outlines{end + 1} = [x, y]; %#ok<AGROW>
            colors(end + 1, :) = color; %#ok<AGROW>
        end
    end
end
