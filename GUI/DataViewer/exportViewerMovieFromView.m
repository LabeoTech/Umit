function result = exportViewerMovieFromView(view, opts, progressFcn)
%EXPORTVIEWERMOVIEFROMVIEW Render a DataViewer view to MP4 from dialog options.
%
%   result = exportViewerMovieFromView(view, opts)
%   result = exportViewerMovieFromView(view, opts, progressFcn)
%
%   Maps the viewer state (VIEW, built by DataViewer) and the options chosen
%   in promptExportMovie (OPTS) onto exportViewerMovie. No user interface.
%
%   VIEW fields:
%       FrameFcn        - @(k) [Y X] frame as displayed (normal or event view).
%       NumFrames       - Displayed frame count.
%       Time            - [1 x NumFrames] time of each frame in the viewer's own
%                         x units (seconds, or frame numbers without a rate).
%       SourceFrameRate - Data rate in Hz; [] or non-positive when unknown.
%       Colormap        - [n x 3] colormap shown (Invert already applied).
%       CLim            - [lo hi] image color limits.
%       ROIList         - DataViewer ROIList struct array (may be empty).
%       Crosshair       - [x y] pixel, or [] when none.
%       ShowCrosshair   - True when the viewer shows the crosshair (the movie
%                         follows it; the dialog has no such option).
%       PlotAxes        - Temporal profile axes ([] for none).
%       TraceYLim       - [lo hi] y limits of the temporal profile ([] to fit).
%       ExcludeHandles, EventPatches, LabelOverrides - see collectViewerPlotData.
%       FileLabel       - Text for the movie title.
%       ColorbarLabel   - Text beside the colorbar ('' for none).
%
%   OPTS fields (promptExportMovie): Folder, FileName, Multiplier,
%   WindowSeconds ([] = whole recording), Resolution [w h], Quality (0-100),
%   FirstFrame, LastFrame, IncludeTraces.
%
%   progressFcn - optional @(fraction) returning true to cancel.
%
%   Output: the exportViewerMovie result struct.

    arguments
        view (1, 1) struct
        opts (1, 1) struct
        progressFcn = []
    end

    nFrames = view.NumFrames;
    first = opts.FirstFrame;
    last = opts.LastFrame;
    if ~(isscalar(first) && isscalar(last) && first >= 1 && last >= first && last <= nFrames ...
            && first == round(first) && last == round(last))
        error('Umitoolbox:ExportViewerMovie:badFrameRange', ...
            'The frame range must be whole numbers with 1 <= first <= last <= %d.', nFrames);
    end
    if ~(isscalar(opts.Multiplier) && isfinite(opts.Multiplier) && opts.Multiplier > 0)
        error('Umitoolbox:ExportViewerMovie:badMultiplier', ...
            'The frame rate multiplier must be a positive number.');
    end
    if ~isempty(opts.WindowSeconds) && ~(isscalar(opts.WindowSeconds) && ...
            isfinite(opts.WindowSeconds) && opts.WindowSeconds > 0)
        error('Umitoolbox:ExportViewerMovie:badWindow', ...
            'The sliding window must be a positive number of seconds.');
    end
    if ~isfolder(opts.Folder)
        error('Umitoolbox:ExportViewerMovie:missingFolder', ...
            'The output folder does not exist: "%s".', opts.Folder);
    end
    name = char(string(opts.FileName));
    if isempty(strtrim(name)) || ~isempty(regexp(name, '[\\/:*?"<>|]', 'once'))
        error('Umitoolbox:ExportViewerMovie:badFileName', ...
            'The file name is empty or contains characters that are not allowed.');
    end
    [~, ~, ext] = fileparts(name);
    if ~strcmpi(ext, '.mp4')
        name = [name '.mp4'];
    end
    outFile = fullfile(opts.Folder, name);

    frameRate = view.SourceFrameRate;
    rateKnown = isscalar(frameRate) && isfinite(frameRate) && frameRate > 0;
    if ~rateKnown
        frameRate = 10;                  % viewer default playback rate
    end

    frames = first:last;
    args = { ...
        'FrameNumbers', frames, ...
        'TotalFrames', nFrames, ...
        'SourceFrameRate', frameRate, ...
        'PlaybackSpeed', opts.Multiplier, ...
        'Time', double(view.Time(frames)), ...
        'TimeIsSeconds', rateKnown, ...
        'Colormap', view.Colormap, ...
        'CLim', view.CLim, ...
        'ColorbarLabel', view.ColorbarLabel, ...
        'FileLabel', view.FileLabel, ...
        'Resolution', opts.Resolution, ...
        'Quality', opts.Quality, ...
        'Layout', 'side', ...
        'ProgressFcn', progressFcn};

    [outlines, colors] = collectViewerROIOutlines(view.ROIList);
    if ~isempty(outlines)
        args = [args, {'ROIOutlines', outlines, 'ROIColors', colors}];
    end

    % The crosshair follows DataViewer's own show/hide setting; it is not an option.
    if view.ShowCrosshair && ~isempty(view.Crosshair)
        args = [args, {'ShowCrosshair', true, 'Crosshair', double(view.Crosshair(:).')}];
    end

    if opts.IncludeTraces && ~isempty(view.PlotAxes) && isgraphics(view.PlotAxes)
        plotData = collectViewerPlotData(view.PlotAxes, ...
            'Exclude', view.ExcludeHandles, ...
            'EventPatches', view.EventPatches, ...
            'Labels', view.LabelOverrides);
        if ~isempty(plotData.Traces)
            args = [args, { ...
                'Traces', plotData.Traces, ...
                'TraceTime', plotData.TraceTime, ...
                'TraceNames', plotData.TraceNames, ...
                'TraceColors', plotData.TraceColors, ...
                'EventWindows', plotData.EventWindows, ...
                'TraceWindow', opts.WindowSeconds, ...
                'TraceYLim', view.TraceYLim}];
            if ~isempty(plotData.EventLabel)
                args = [args, {'EventLabel', plotData.EventLabel}];
            end
        end
    end

    result = exportViewerMovie(outFile, view.FrameFcn, args{:});
end
