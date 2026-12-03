function plan = planViewerMovieFrames(nFrames, sourceRate, speed, outputRate)
%PLANVIEWERMOVIEFRAMES Which source frames a movie shows, as DataViewer plays them.
%
%   plan = planViewerMovieFrames(nFrames, sourceRate, speed)
%   plan = planViewerMovieFrames(nFrames, sourceRate, speed, outputRate)
%
%   The movie file keeps a fixed frame rate. Like DataViewer's playback
%   (movieTimerTick), the frame shown at movie time t is the one at data time
%   t * speed: frames are dropped when the speed outruns the file rate, and
%   repeated when it is slower (slow motion).
%
%   Inputs:
%       nFrames    - Number of frames in the selected range.
%       sourceRate - Data frame rate in Hz; NaN or non-positive when unknown
%                    (DataViewer then plays at 10 fps).
%       speed      - Speed factor (the playback speed dropdown: 0.25, 0.5, 1,
%                    2, 4). Default 1.
%       outputRate - Frame rate of the movie file in fps. Default: the data
%                    rate rounded, at most 30 fps (at least 1), so it does not
%                    change with the speed.
%
%   Output fields:
%       OutputFrameRate - fps of the movie file.
%       TargetRate      - Data frames per second of movie time (rate * speed).
%       Positions       - [1 x NumOutput] index (1..nFrames) of the source frame
%                         shown by each output frame.
%       NumOutput       - Output frames written.
%       NumRendered     - Distinct source frames, i.e. frames that must be
%                         rendered (a repeated frame is written again for free).
%       DurationSeconds - Length of the movie.
%       SourceRateKnown - False when the 10 fps fallback was used.

    arguments
        nFrames (1, 1) double {mustBePositive, mustBeInteger}
        sourceRate (1, 1) double = NaN
        speed (1, 1) double {mustBePositive, mustBeFinite} = 1
        outputRate double = []
    end

    rateKnown = isfinite(sourceRate) && sourceRate > 0;
    if ~rateKnown
        sourceRate = 10;
    end
    if isempty(outputRate)
        outputRate = max(1, min(round(sourceRate), 30));
    end

    targetRate = sourceRate * speed;
    numOutput = max(1, ceil(nFrames * outputRate / targetRate - 1e-9));
    positions = floor((0:numOutput - 1) * targetRate / outputRate + 1e-9) + 1;
    positions = min(positions, nFrames);

    plan = struct( ...
        'OutputFrameRate', outputRate, ...
        'TargetRate', targetRate, ...
        'Positions', positions, ...
        'NumOutput', numOutput, ...
        'NumRendered', numel(unique(positions)), ...
        'DurationSeconds', numOutput / outputRate, ...
        'SourceRateKnown', rateKnown);
end
