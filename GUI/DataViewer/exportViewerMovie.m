function result = exportViewerMovie(outFile, frameSource, varargin)
%EXPORTVIEWERMOVIE Render DataViewer-style frames to an MPEG-4 movie.
%
%   result = exportViewerMovie(outFile, frames)
%   result = exportViewerMovie(outFile, @(k) frame_k, 'FrameNumbers', idx, ...)
%   result = exportViewerMovie(outFile, frames, Name, Value, ...)
%
%   Draws, on a hidden figure, what the DataViewer window shows (image axes
%   with ticks and labels, ROI outlines, optional crosshair, temporal
%   profile with event shading), plus the things a movie needs because it has
%   no controls: a colorbar, a moving time cursor on the traces and a time
%   readout in the title. The figure is rendered off screen, so the result is
%   independent of the window size, other windows, and dialogs.
%
%   The function holds no DataViewer state. The caller passes what is on
%   screen (frames, clip limits, colormap, ROI geometry, traces, event
%   windows). A DataViewer callback gathers these and calls this function.
%
%   Inputs:
%       outFile     - Output path. '.mp4' is appended when no extension is given.
%       frameSource - Either a numeric [Y X N] array, or a function handle
%                     @(k) returning one [Y X] frame for source index k
%                     (for example @(k) src.getFrame(k)), which keeps RAM
%                     use at one frame.
%
%   Name-Value options:
%       FrameNumbers    - Source indices to render, in order. Default: 1:N for an
%                         array; required for a function handle.
%       TotalFrames     - Total frame count shown in the title ("Frame k/Total").
%                         Default: size(frames,3) or max(FrameNumbers).
%       SourceFrameRate - Frame rate of the data in Hz. Default: 10.
%       PlaybackSpeed   - Speed factor, as in DataViewer's playback speed
%                         dropdown (0.25, 0.5, 1, 2, 4). The movie file keeps a
%                         fixed frame rate; faster speeds drop frames and slower
%                         speeds repeat them (planViewerMovieFrames). Default: 1.
%       OutputFrameRate - Frame rate of the movie file in fps. Default: the data
%                         rate rounded, at most 30, independent of the speed.
%       ShowSpeedTag    - Write the frame rate multiplier ("Movie speed: 2x") at
%                         the bottom left of the frame, outside the image.
%                         Default: true.
%       Time            - Time in seconds of each rendered frame (the readout and
%                         the cursor position), same coordinates as TraceTime.
%                         Default: (FrameNumbers-1)/SourceFrameRate.
%       Traces          - [nTrace x nTime] trace matrix. Default: none (the image
%                         then fills the frame).
%       TraceTime       - [1 x nTime] time vector of Traces. Default:
%                         (0:nTime-1)/SourceFrameRate.
%       TraceNames      - Cellstr/string, one per trace (legend).
%       TraceColors     - [nTrace x 3] RGB. Default: DataViewer-like palette.
%       TraceWindow     - Width in seconds of a sliding window on the trace
%                         axes. The data drift past a cursor that stays at a
%                         fixed position, so the panel keeps its proportions
%                         for any recording length. Ignored (full range shown)
%                         when the window is not shorter than the traces, or
%                         when empty. The y limits stay fixed. Default: 20.
%       CursorPosition  - Position of the cursor in the sliding window, from 0
%                         (left edge) to 1 (right edge). Default: 0.5.
%       TraceYLim       - [lo hi] y limits of the trace axes (DataViewer binds
%                         them to the image color limits). Default: [] (fit
%                         the data with a small margin).
%       TimeIsSeconds   - False when the data have no frame rate: the time axis
%                         is then labeled "Frame" and the title has no time
%                         readout. Default: true.
%       TraceYLabel     - Default: 'Amplitude'.
%       TraceTitle      - Default: 'Temporal Profile'.
%       EventWindows    - [nEvent x 2] onset/offset in seconds (TraceTime
%                         coordinates), drawn as shaded bands.
%       EventLabel      - Legend text of the bands. Default: 'Event'.
%       ROIOutlines     - Cell array of [nPts x 2] [x y] polygons, in pixel units.
%       ROIColors       - [nROI x 3] RGB. Default: red.
%       Colormap        - Colormap name or [n x 3] matrix. Default: 'parula'.
%       CLim            - [lo hi] color limits, fixed for the whole movie.
%                         Default: 1st-99.5th percentile of sampled frames.
%       ShowColorbar    - Default: true.
%       ColorbarLabel   - Default: ''.
%       ShowCrosshair   - Default: false.
%       Crosshair       - [x y] pixel position of the crosshair.
%       FileLabel       - Text before the frame counter in the title.
%       FooterText      - Text after the speed tag in the line under the plots.
%                         Default: none.
%       Layout          - 'side' (image left, traces right; default) or
%                         'stacked' (image top, traces full width below).
%       Resolution      - [width height] of the movie in pixels. Default:
%                         [1920 1080]. Rounded up to even numbers (H.264).
%       Quality         - VideoWriter quality, 0-100. Default: 80.
%       ProgressFcn     - @(fraction) -> logical. Called every few frames;
%                         return true to cancel (the partial file is kept).
%
%   Output:
%       result - struct with fields File, FramesWritten (frames in the file),
%                FramesRequested (frames the plan calls for), FramesRendered
%                (distinct source frames drawn), Cancelled, FrameRate,
%                FrameSize ([height width]).
%
%   Example:
%       exportViewerMovie('demo.mp4', @(k) src.getFrame(k), ...
%           'FrameNumbers', 1:300, 'SourceFrameRate', src.FrameRateHz, ...
%           'Traces', roiTraces, 'TraceNames', {'ROI_1'}, ...
%           'ROIOutlines', {roiPolygon});

    p = inputParser;
    p.FunctionName = 'exportViewerMovie';
    addRequired(p, 'outFile', @(x) ischar(x) || (isstring(x) && isscalar(x)));
    addRequired(p, 'frameSource', @(x) isnumeric(x) || isa(x, 'function_handle'));
    addParameter(p, 'FrameNumbers', [], @(x) isnumeric(x) && isvector(x));
    addParameter(p, 'TotalFrames', [], @(x) isempty(x) || (isscalar(x) && x >= 1));
    addParameter(p, 'SourceFrameRate', 10, @(x) isscalar(x) && isfinite(x) && x > 0);
    addParameter(p, 'PlaybackSpeed', 1, @(x) isscalar(x) && isfinite(x) && x > 0);
    addParameter(p, 'OutputFrameRate', [], @(x) isempty(x) || (isscalar(x) && isfinite(x) && x > 0));
    addParameter(p, 'ShowSpeedTag', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'Time', [], @(x) isnumeric(x) && isvector(x));
    addParameter(p, 'Traces', [], @isnumeric);
    addParameter(p, 'TraceTime', [], @(x) isnumeric(x) && isvector(x));
    addParameter(p, 'TraceNames', {}, @(x) iscellstr(x) || isstring(x));
    addParameter(p, 'TraceColors', [], @isnumeric);
    addParameter(p, 'TraceWindow', 20, @(x) isempty(x) || (isscalar(x) && isfinite(x) && x > 0));
    addParameter(p, 'CursorPosition', 0.5, @(x) isscalar(x) && x >= 0 && x <= 1);
    addParameter(p, 'TraceYLim', [], @(x) isempty(x) || (isnumeric(x) && numel(x) == 2 && x(2) > x(1)));
    addParameter(p, 'TimeIsSeconds', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'TraceYLabel', 'Amplitude', @(x) ischar(x) || isstring(x));
    addParameter(p, 'TraceTitle', 'Temporal Profile', @(x) ischar(x) || isstring(x));
    addParameter(p, 'EventWindows', zeros(0, 2), @(x) isnumeric(x) && (isempty(x) || size(x, 2) == 2));
    addParameter(p, 'EventLabel', 'Event', @(x) ischar(x) || isstring(x));
    addParameter(p, 'ROIOutlines', {}, @iscell);
    addParameter(p, 'ROIColors', [], @isnumeric);
    addParameter(p, 'Colormap', 'parula', @(x) ischar(x) || isstring(x) || (isnumeric(x) && size(x, 2) == 3));
    addParameter(p, 'CLim', [], @(x) isempty(x) || (isnumeric(x) && numel(x) == 2 && x(2) > x(1)));
    addParameter(p, 'ShowColorbar', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'ColorbarLabel', '', @(x) ischar(x) || isstring(x));
    addParameter(p, 'ShowCrosshair', false, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'Crosshair', [], @(x) isempty(x) || (isnumeric(x) && numel(x) == 2));
    addParameter(p, 'FileLabel', '', @(x) ischar(x) || isstring(x));
    addParameter(p, 'FooterText', [], @(x) ischar(x) || isstring(x));
    addParameter(p, 'Layout', 'side', @(x) any(strcmpi(char(x), {'side', 'stacked'})));
    addParameter(p, 'Resolution', [1920 1080], @(x) isnumeric(x) && numel(x) == 2 && all(x >= 160));
    addParameter(p, 'Quality', 80, @(x) isscalar(x) && x >= 0 && x <= 100);
    addParameter(p, 'ProgressFcn', [], @(x) isempty(x) || isa(x, 'function_handle'));
    parse(p, outFile, frameSource, varargin{:});
    o = p.Results;

    % ---- frame source ----------------------------------------------------
    if isnumeric(frameSource)
        if ndims(frameSource) > 3 || size(frameSource, 3) < 1
            error('Umitoolbox:ExportViewerMovie:badFrames', ...
                'frames must be a numeric [Y X N] array.');
        end
        getFrameFcn = @(k) frameSource(:, :, k);
        if isempty(o.FrameNumbers)
            o.FrameNumbers = 1:size(frameSource, 3);
        end
        if isempty(o.TotalFrames)
            o.TotalFrames = size(frameSource, 3);
        end
    else
        if isempty(o.FrameNumbers)
            error('Umitoolbox:ExportViewerMovie:missingFrameNumbers', ...
                'FrameNumbers is required when frameSource is a function handle.');
        end
        getFrameFcn = frameSource;
        if isempty(o.TotalFrames)
            o.TotalFrames = max(o.FrameNumbers);
        end
    end
    frameNumbers = double(o.FrameNumbers(:).');
    nSel = numel(frameNumbers);
    plan = planViewerMovieFrames(nSel, o.SourceFrameRate, o.PlaybackSpeed, o.OutputFrameRate);
    nOut = plan.NumOutput;

    if isempty(o.Time)
        timeVec = (frameNumbers - 1) / o.SourceFrameRate;
    else
        timeVec = double(o.Time(:).');
        if numel(timeVec) ~= nSel
            error('Umitoolbox:ExportViewerMovie:timeSize', ...
                'Time must have one value per selected frame (%d).', nSel);
        end
    end

    firstFrame = double(getFrameFcn(frameNumbers(1)));
    [ny, nx] = size(firstFrame);

    % ---- traces ----------------------------------------------------------
    hasTraces = ~isempty(o.Traces);
    traces = double(o.Traces);
    if hasTraces
        nTrace = size(traces, 1);
        if isempty(o.TraceTime)
            traceTime = (0:size(traces, 2) - 1) / o.SourceFrameRate;
        else
            traceTime = double(o.TraceTime(:).');
        end
        if numel(traceTime) ~= size(traces, 2)
            error('Umitoolbox:ExportViewerMovie:traceSize', ...
                'TraceTime must have one value per column of Traces.');
        end
        traceNames = cellstr(string(o.TraceNames));
        if isempty(traceNames)
            traceNames = arrayfun(@(i) sprintf('Trace %d', i), 1:nTrace, 'UniformOutput', false);
        elseif numel(traceNames) ~= nTrace
            error('Umitoolbox:ExportViewerMovie:traceNames', ...
                'TraceNames must have one entry per trace (%d).', nTrace);
        end
        traceColors = o.TraceColors;
        if isempty(traceColors)
            traceColors = defaultTraceColors(nTrace);
        end
    end

    useWindow = hasTraces && ~isempty(o.TraceWindow) && ...
        o.TraceWindow < (traceTime(end) - traceTime(1));
    windowOffsets = [-o.CursorPosition, 1 - o.CursorPosition] * max([double(o.TraceWindow), 0]);

    % ---- colormap and color limits ---------------------------------------
    if isnumeric(o.Colormap)
        cmap = o.Colormap;
    else
        cmap = feval(char(o.Colormap), 256);
    end
    clim = o.CLim;
    if isempty(clim)
        clim = autoColorLimits(getFrameFcn, frameNumbers);
    end

    % ---- video file ------------------------------------------------------
    outFile = char(string(outFile));
    [outDir, ~, ext] = fileparts(outFile);
    if isempty(ext)
        outFile = [outFile '.mp4'];
    end
    if ~isempty(outDir) && ~isfolder(outDir)
        error('Umitoolbox:ExportViewerMovie:missingFolder', ...
            'Output folder does not exist: "%s".', outDir);
    end

    W = 2 * ceil(o.Resolution(1) / 2);
    H = 2 * ceil(o.Resolution(2) / 2);
    layout = lower(char(o.Layout));
    if ~hasTraces
        layout = 'imageonly';
    end
    % Bottom-left line under the plots: the speed tag (outside the image, so it
    % is not mistaken for part of the data) and the optional footer text.
    footerParts = {};
    if o.ShowSpeedTag
        footerParts{end + 1} = sprintf('Movie speed: %gx', o.PlaybackSpeed);
    end
    if ~isempty(char(string(o.FooterText)))
        footerParts{end + 1} = char(string(o.FooterText));
    end
    footer = strjoin(footerParts, '     |     ');
    hasFooter = ~isempty(footer);
    L = computeLayout(layout, W, H, nx / ny, o.ShowColorbar, hasFooter);
    fs = 15 * H / 1080;                       % font size in points

    fig = figure('Visible', 'off', 'Color', 'w', 'MenuBar', 'none', ...
        'ToolBar', 'none', 'Units', 'pixels', 'Position', [50 50 W H], ...
        'InvertHardcopy', 'off', 'Resize', 'off');
    cleanupFig = onCleanup(@() close(fig));
    nrm = @(r) [r(1) / W, r(2) / H, r(3) / W, r(4) / H];
    fontName = 'Arial';

    % ---- image axes ------------------------------------------------------
    axImg = axes(fig, 'Units', 'normalized', 'Position', nrm(L.image));
    hImg = imagesc(axImg, firstFrame);
    axImg.CLim = clim;
    colormap(axImg, cmap);
    axis(axImg, 'image');
    axImg.YDir = 'reverse';
    axImg.XLim = [0.5, nx + 0.5];
    axImg.YLim = [0.5, ny + 0.5];
    axImg.FontSize = fs;
    axImg.FontName = fontName;
    axImg.TickDir = 'out';
    axImg.Box = 'on';
    xlabel(axImg, 'X (px)');
    ylabel(axImg, 'Y (px)');
    hold(axImg, 'on');
    for iRoi = 1:numel(o.ROIOutlines)
        poly = o.ROIOutlines{iRoi};
        if isempty(o.ROIColors)
            c = [1 0 0];
        else
            c = o.ROIColors(mod(iRoi - 1, size(o.ROIColors, 1)) + 1, :);
        end
        plot(axImg, poly([1:end 1], 1), poly([1:end 1], 2), '-', ...
            'Color', c, 'LineWidth', 2 * H / 1080 + 0.5);
    end
    if o.ShowCrosshair && ~isempty(o.Crosshair)
        xline(axImg, o.Crosshair(1), '-', 'Color', [0.25 0.25 0.25]);
        yline(axImg, o.Crosshair(2), '-', 'Color', [0.25 0.25 0.25]);
    end
    hold(axImg, 'off');
    hTitle = title(axImg, '', 'FontWeight', 'normal', 'Interpreter', 'none');

    % ---- colorbar --------------------------------------------------------
    if o.ShowColorbar
        axCb = axes(fig, 'Units', 'normalized', 'Position', nrm(L.colorbar));
        image(axCb, 'XData', [0 1], 'YData', clim, ...
            'CData', linspace(clim(1), clim(2), 256).', 'CDataMapping', 'scaled');
        axCb.CLim = clim;
        colormap(axCb, cmap);
        axCb.YDir = 'normal';
        axCb.XLim = [0 1];
        axCb.YLim = clim;
        axCb.XTick = [];
        axCb.YAxisLocation = 'right';
        axCb.TickDir = 'out';
        axCb.Box = 'on';
        axCb.FontSize = fs;
        axCb.FontName = fontName;
        if ~isempty(char(o.ColorbarLabel))
            ylabel(axCb, char(o.ColorbarLabel), 'Interpreter', 'none');
        end
    end

    % ---- trace axes ------------------------------------------------------
    if hasTraces
        axTr = axes(fig, 'Units', 'normalized', 'Position', nrm(L.traces));
        hold(axTr, 'on');
        yMin = min(traces(:), [], 'omitnan');
        yMax = max(traces(:), [], 'omitnan');
        pad = 0.08 * max(yMax - yMin, eps(max(abs(yMax), 1)));
        if isempty(o.TraceYLim)
            yl = [yMin - pad, yMax + pad];
        else
            yl = double(o.TraceYLim(:).');
        end
        legendHandles = gobjects(0);
        legendLabels = {};
        hEvt = gobjects(0);
        for iEv = 1:size(o.EventWindows, 1)
            t0 = o.EventWindows(iEv, 1);
            t1 = o.EventWindows(iEv, 2);
            hp = patch(axTr, [t0 t1 t1 t0], [yl(1) yl(1) yl(2) yl(2)], ...
                [0.60 0.80 0.95], 'FaceAlpha', 0.45, 'EdgeColor', 'none');
            if iEv == 1
                hEvt = hp;
            end
        end
        for iTr = 1:nTrace
            hl = plot(axTr, traceTime, traces(iTr, :), '-', ...
                'Color', traceColors(mod(iTr - 1, size(traceColors, 1)) + 1, :), ...
                'LineWidth', 1.5 * H / 1080 + 0.3);
            legendHandles(end + 1) = hl; %#ok<AGROW>
            legendLabels{end + 1} = traceNames{iTr}; %#ok<AGROW>
        end
        if ~isempty(hEvt)
            legendHandles(end + 1) = hEvt;
            legendLabels{end + 1} = char(o.EventLabel);
        end
        hCursor = xline(axTr, timeVec(1), '-', 'Color', [0 0 0], ...
            'LineWidth', 1.5 * H / 1080 + 0.3);
        hold(axTr, 'off');
        if useWindow
            axTr.XLim = timeVec(1) + windowOffsets;
            tickSpan = double(o.TraceWindow);
        else
            axTr.XLim = [traceTime(1), traceTime(end)];
            tickSpan = traceTime(end) - traceTime(1);
        end
        % Fixed tick spacing for the whole movie. Automatic ticks are chosen
        % again for every new XLim, so the number of ticks would change from
        % frame to frame while the window slides.
        tickStep = niceTickStep(tickSpan / 6);
        axTr.XAxis.Exponent = 0;
        setTraceXTicks(axTr, tickStep);
        axTr.YLim = yl;
        axTr.FontSize = fs;
        axTr.FontName = fontName;
        axTr.TickDir = 'in';
        axTr.Box = 'on';
        if o.TimeIsSeconds
            xlabel(axTr, 'Time (s)');
        else
            xlabel(axTr, 'Frame');
        end
        ylabel(axTr, char(o.TraceYLabel), 'Interpreter', 'none');
        hTrTitle = title(axTr, char(o.TraceTitle), 'FontWeight', 'bold', 'Interpreter', 'none');
        % Legend above the axes, left-aligned (outside, north-west), so scrolling
        % data never run through it. With many traces it wraps into the fewest
        % columns that fit the axes width and grows upward; the title moves up
        % to clear it, and the axes give up the height the legend needs when
        % there is not enough room above them.
        s = H / 1080;
        lgd = legend(axTr, legendHandles, legendLabels, 'Location', 'none', ...
            'Box', 'off', 'Interpreter', 'none');
        lgd.FontSize = fs;
        lgd.FontName = fontName;
        lgd.Units = 'normalized';
        maxWidth = L.traces(3) / W;
        for nCols = numel(legendHandles):-1:1
            lgd.NumColumns = nCols;
            lgdSize = lgd.Position(3:4);
            if lgdSize(1) <= maxWidth
                break
            end
        end
        legendGap = 6 * s;
        titleGap = 14 * s;
        titleHeight = 34 * s;
        needed = lgdSize(2) * H + legendGap + titleGap + titleHeight;
        deficit = max(0, needed - L.traceHeadroom);
        tracePos = L.traces;
        tracePos(4) = tracePos(4) - deficit;
        axTr.Position = nrm(tracePos);
        lgd.Position = [tracePos(1) / W, (tracePos(2) + tracePos(4) + legendGap) / H, ...
            lgdSize];
        hTrTitle.Units = 'normalized';
        hTrTitle.Position(2) = 1 + (lgdSize(2) * H + titleGap) / tracePos(4);
    end

    % ---- footer ----------------------------------------------------------
    if hasFooter
        axTxt = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1], ...
            'XLim', [0 W], 'YLim', [0 H], 'Visible', 'off');
        text(axTxt, L.margin, L.footerY, footer, 'FontSize', fs * 1.1, ...
            'FontWeight', 'bold', 'FontName', fontName, 'Color', [0.15 0.15 0.15], ...
            'Interpreter', 'none', 'VerticalAlignment', 'middle');
    end

    % ---- write frames ----------------------------------------------------
    % The file keeps a fixed frame rate; plan.Positions says which selected
    % frame each output frame shows (frames dropped or repeated, as in
    % DataViewer's playback). A repeated frame is written again, not redrawn.
    vw = VideoWriter(outFile, 'MPEG-4');
    vw.FrameRate = plan.OutputFrameRate;
    vw.Quality = o.Quality;
    open(vw);
    cleanupVw = onCleanup(@() closeIfOpen(vw));

    cancelled = false;
    nWritten = 0;
    nRendered = 0;
    previousPosition = 0;
    img = [];
    for j = 1:nOut
        pos = plan.Positions(j);
        if pos ~= previousPosition
            k = frameNumbers(pos);
            if j > 1
                hImg.CData = getFrameFcn(k);
            end
            if o.TimeIsSeconds
                label = sprintf('Frame %d/%d  |  t = %.2f s', k, o.TotalFrames, timeVec(pos));
            else
                label = sprintf('Frame %d/%d', k, o.TotalFrames);
            end
            if ~isempty(char(o.FileLabel))
                label = sprintf('%s  |  %s', char(o.FileLabel), label);
            end
            hTitle.String = label;
            if hasTraces
                hCursor.Value = timeVec(pos);
                if useWindow
                    axTr.XLim = timeVec(pos) + windowOffsets;
                    setTraceXTicks(axTr, tickStep);
                end
            end
            img = print(fig, '-RGBImage', '-r96');
            if size(img, 1) ~= H || size(img, 2) ~= W
                img = imresize(img, [H W]);
            end
            previousPosition = pos;
            nRendered = nRendered + 1;
        end
        writeVideo(vw, img);
        nWritten = nWritten + 1;

        if ~isempty(o.ProgressFcn) && (mod(j, 5) == 0 || j == nOut)
            if o.ProgressFcn(j / nOut)
                cancelled = true;
                break
            end
        end
    end

    close(vw);
    result = struct('File', outFile, 'FramesWritten', nWritten, ...
        'FramesRequested', nOut, 'FramesRendered', nRendered, ...
        'Cancelled', cancelled, 'FrameRate', vw.FrameRate, 'FrameSize', [H W]);
end

function L = computeLayout(layout, W, H, aspect, showCb, hasFooter)
%COMPUTELAYOUT Pixel rectangles [x y w h] (origin bottom-left) for each element.

    s = H / 1080;
    L.margin = 40 * s;
    L.footerY = 28 * s;
    if hasFooter
        footerH = 56 * s;
    else
        footerH = 24 * s;          % just a bottom margin
    end
    top = 70 * s;                  % room for the image title
    left = 120 * s;                % y tick labels + y label
    bottom = 100 * s;              % x tick labels + x label
    cbW = 26 * s;
    cbGap = 22 * s;
    cbRight = 105 * s;             % tick labels and label right of the colorbar
    if ~showCb
        cbW = 0;
        cbGap = 0;
        cbRight = 30 * s;
    end

    contentX = L.margin;
    contentY = footerH;
    contentW = W - 2 * L.margin;
    contentH = H - footerH - L.margin;

    switch layout
        case 'side'
            imgRegion = [contentX, contentY, 0.56 * contentW, contentH];
            trRegion = [contentX + 0.58 * contentW, contentY, 0.42 * contentW, contentH];
        case 'stacked'
            imgRegion = [contentX, contentY + 0.36 * contentH, contentW, 0.64 * contentH];
            trRegion = [contentX, contentY, contentW, 0.36 * contentH];
        otherwise                  % image only
            imgRegion = [contentX, contentY, contentW, contentH];
            trRegion = [];
    end

    availW = imgRegion(3) - left - cbGap - cbW - cbRight;
    availH = imgRegion(4) - top - bottom;
    bw = min(availW, availH * aspect);
    bh = bw / aspect;
    totalW = left + bw + cbGap + cbW + cbRight;
    x0 = imgRegion(1) + (imgRegion(3) - totalW) / 2 + left;
    y0 = imgRegion(2) + bottom + (availH - bh) / 2;
    L.image = [x0, y0, bw, bh];
    L.colorbar = [x0 + bw + cbGap, y0, max(cbW, 1), bh];

    if isempty(trRegion)
        L.traces = [];
        L.traceHeadroom = 0;
    elseif strcmp(layout, 'side')
        trLeft = 130 * s;
        % Same top and bottom as the image box, so the two panels line up.
        L.traces = [trRegion(1) + trLeft, y0, ...
            trRegion(3) - trLeft - 30 * s, bh];
        % Room above the axes for the legend and the title: up to the frame top.
        L.traceHeadroom = H - (y0 + bh) - 10 * s;
    else
        trLeft = 150 * s;
        L.traces = [trRegion(1) + trLeft, trRegion(2) + 90 * s, ...
            trRegion(3) - trLeft - 60 * s, trRegion(4) - 90 * s - 60 * s];
        % Room above the axes: the gap below the image's x label.
        L.traceHeadroom = 80 * s;
    end
end

function step = niceTickStep(rawStep)
%NICETICKSTEP Round a tick spacing to 1, 2 or 5 times a power of ten.

    if ~(isfinite(rawStep) && rawStep > 0)
        step = 1;
        return
    end
    magnitude = 10 ^ floor(log10(rawStep));
    fraction = rawStep / magnitude;
    if fraction < 1.5
        nice = 1;
    elseif fraction < 3.5
        nice = 2;
    elseif fraction < 7.5
        nice = 5;
    else
        nice = 10;
    end
    step = nice * magnitude;
end

function setTraceXTicks(ax, step)
%SETTRACEXTICKS Ticks at multiples of step inside the current XLim.
%
%   Multiples of one fixed step, with labels of one fixed number of decimals,
%   so the tick count and the label width do not change as the window slides.

    limits = ax.XLim;
    ticks = (ceil(limits(1) / step - 1e-9):floor(limits(2) / step + 1e-9)) * step;
    decimals = max(0, -floor(log10(step) + 1e-9));
    ax.XTick = ticks;
    ax.XTickLabel = arrayfun(@(t) sprintf('%.*f', decimals, t), ticks, ...
        'UniformOutput', false);
end

function clim = autoColorLimits(getFrameFcn, frameNumbers)
%AUTOCOLORLIMITS 1st-99.5th percentile over up to 20 sampled frames.

    idx = unique(round(linspace(1, numel(frameNumbers), min(20, numel(frameNumbers)))));
    vals = [];
    for i = idx
        f = double(getFrameFcn(frameNumbers(i)));
        vals = [vals; f(1:max(1, floor(numel(f) / 4000)):end).']; %#ok<AGROW>
    end
    vals = sort(vals(isfinite(vals)));
    if isempty(vals)
        clim = [0 1];
        return
    end
    lo = vals(max(1, round(0.01 * numel(vals))));
    hi = vals(min(numel(vals), round(0.995 * numel(vals))));
    if hi <= lo
        hi = lo + 1;
    end
    clim = [lo hi];
end

function colors = defaultTraceColors(n)
%DEFAULTTRACECOLORS First trace red, then a colorblind-friendly set.

    base = [1.00 0.00 0.00
            0.00 0.45 0.74
            0.00 0.62 0.45
            0.90 0.62 0.00
            0.80 0.47 0.65
            0.34 0.71 0.91
            0.84 0.37 0.00];
    colors = base(mod((1:n) - 1, size(base, 1)) + 1, :);
end

function closeIfOpen(vw)
%CLOSEIFOPEN Close a VideoWriter that is still open (cleanup helper).

    try
        close(vw);
    catch
        % Already closed.
    end
end
