classdef DataViewerSplash < handle
%DATAVIEWERSPLASH Small start-up window shown while DataViewer builds its interface.
%
%   splash = DataViewerSplash
%   splash = DataViewerSplash(message)
%   splash = DataViewerSplash(message, 'Visible', false)
%
%   Shows the DataViewer logo, the toolbox version and one status line in a
%   small centered window. It uses a classic figure rather than a uifigure
%   because it opens in a fraction of a second, which is the point of a
%   splash screen.
%
%   The splash never interrupts start-up: if the window cannot be created
%   or drawn, every method becomes a no-op.
%
%   Methods:
%       setMessage(splash, text) - Replace the status line.
%       isOpen(splash)           - True while the window exists.
%       close(splash)            - Close the window, keep the object (idempotent).
%       delete(splash)           - Destroy the object and its window.
%
%   Typical use inside a start-up routine:
%       splash = DataViewerSplash('Starting DataViewer...');
%       cleanup = onCleanup(@() delete(splash));
%       splash.setMessage('Applying preferences...');

    properties (Access = private)
        Figure matlab.ui.Figure = matlab.ui.Figure.empty
        MessageText matlab.graphics.primitive.Text = matlab.graphics.primitive.Text.empty
    end

    methods
        function obj = DataViewerSplash(message, options)
            arguments
                message (1, 1) string = "Starting DataViewer..."
                options.Visible (1, 1) logical = true
            end

            try
                obj.build(message, options.Visible);
            catch
                obj.closeFigure();
            end
        end

        function setMessage(obj, text)
            %SETMESSAGE Replace the status line and repaint.
            arguments
                obj
                text (1, 1) string
            end

            if ~obj.isOpen() || isempty(obj.MessageText) || ~isvalid(obj.MessageText)
                return
            end
            try
                obj.MessageText.String = char(text);
                drawnow limitrate nocallbacks
            catch
            end
        end

        function tf = isOpen(obj)
            %ISOPEN True while the splash window exists.
            tf = ~isempty(obj.Figure) && isvalid(obj.Figure);
        end

        function close(obj)
            %CLOSE Close the window; safe to call more than once.
            obj.closeFigure();
        end

        function delete(obj)
            obj.closeFigure();
        end
    end

    methods (Access = private)
        function build(obj, message, isVisible)
            width = 440;
            height = 220;
            screen = get(groot, 'ScreenSize');
            left = max(1, round((screen(3) - width) / 2));
            bottom = max(1, round((screen(4) - height) / 2));

            obj.Figure = figure( ...
                'Visible', 'off', ...
                'Name', 'DataViewer', ...
                'NumberTitle', 'off', ...
                'MenuBar', 'none', ...
                'ToolBar', 'none', ...
                'Resize', 'off', ...
                'Color', 'w', ...
                'IntegerHandle', 'off', ...
                'HandleVisibility', 'off', ...
                'CloseRequestFcn', @(~, ~) [], ...
                'Position', [left bottom width height]);

            ax = axes(obj.Figure, ...
                'Units', 'normalized', ...
                'Position', [0 0 1 1], ...
                'XLim', [0 width], ...
                'YLim', [0 height], ...
                'YDir', 'reverse', ...
                'Visible', 'off');
            hold(ax, 'on')

            logoFile = DataViewerSplash.findLogoFile();
            if ~isempty(logoFile)
                [img, ~, alpha] = imread(logoFile);
                if isempty(alpha)
                    alpha = ones(size(img, 1), size(img, 2));
                end
                image(ax, [24 164], [40 180], img, 'AlphaData', alpha);
            end

            text(ax, 190, 78, 'DataViewer', ...
                'FontSize', 24, 'FontWeight', 'bold', 'Color', [0 0 0], ...
                'Interpreter', 'none', 'VerticalAlignment', 'middle');
            text(ax, 192, 114, DataViewerSplash.versionText(), ...
                'FontSize', 11, 'Color', [0.4 0.4 0.4], ...
                'Interpreter', 'none', 'VerticalAlignment', 'middle');
            obj.MessageText = text(ax, 192, 160, char(message), ...
                'FontSize', 11, 'Color', [0.85 0.1 0.1], ...
                'Interpreter', 'none', 'VerticalAlignment', 'middle');

            if isVisible
                obj.Figure.Visible = 'on';
                drawnow
                % A displayed figure has resolved the native light/dark theme
                % (R2025a+): cache it so the rest of start-up follows it
                % without showing another window.
                try
                    getNativeThemeMode('Figure', obj.Figure);
                catch
                end
            end
        end

        function closeFigure(obj)
            if ~isempty(obj.Figure) && isvalid(obj.Figure)
                % CloseRequestFcn ignores user clicks, so delete directly.
                delete(obj.Figure);
            end
            obj.Figure = matlab.ui.Figure.empty;
            obj.MessageText = matlab.graphics.primitive.Text.empty;
        end
    end

    methods (Static, Access = private)
        function logoFile = findLogoFile()
            %FINDLOGOFILE Locate dataviewer-logo.png (GUI/icons, or the deployed copy).
            logoFile = '';
            candidate = which('dataviewer-logo.png');
            if isempty(candidate)
                here = fileparts(mfilename('fullpath'));
                candidate = fullfile(fileparts(here), 'icons', 'dataviewer-logo.png');
            end
            if isfile(candidate)
                logoFile = candidate;
            end
        end

        function textValue = versionText()
            %VERSIONTEXT Toolbox version string, empty when unavailable.
            textValue = '';
            try
                versionFile = fullfile(fileparts(which('updateVersionTag')), ...
                    'umit_version.txt');
                if isfile(versionFile)
                    textValue = strip(fileread(versionFile));
                end
            catch
            end
        end
    end
end
