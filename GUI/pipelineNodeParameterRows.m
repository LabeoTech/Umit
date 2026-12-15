function rows = pipelineNodeParameterRows(node)
%PIPELINENODEPARAMETERROWS The parameters of one pipeline step, ready to display.
%
%   ROWS = PIPELINENODEPARAMETERROWS(NODE) returns a struct array with the
%   fields name, value, default (display text) and changed (true when the
%   current value differs from the default) for the parameters of NODE, a
%   PipelineManager node. A step without parameters gives an empty array.
%
%   Used by the hover card of the PipelineManagerTool graph.

rows = struct('name', {}, 'value', {}, 'default', {}, 'changed', {});

if ~isstruct(node) || ~isfield(node, 'info') || ~isstruct(node.info) || ...
        ~isfield(node.info, 'parameters') || isempty(node.info.parameters)
    return
end

params = node.info.parameters;
for k = 1:numel(params)
    p = params(k);
    hasValue = isfield(p, 'value');
    hasDefault = isfield(p, 'default');
    value = [];
    defaultValue = [];
    if hasValue
        value = p.value;
    end
    if hasDefault
        defaultValue = p.default;
    end
    if ~hasValue
        value = defaultValue;
    end

    rows(end+1) = struct( ...
        'name', char(string(p.name)), ...
        'value', iDisplay(value), ...
        'default', iDisplay(defaultValue), ...
        'changed', ~isequaln(value, defaultValue)); %#ok<AGROW>
end
end

function text = iDisplay(value)
maxLength = 40;

if ischar(value) || (isstring(value) && isscalar(value))
    text = char(string(value));
elseif islogical(value) && isscalar(value)
    if value
        text = 'true';
    else
        text = 'false';
    end
elseif isnumeric(value) && isscalar(value)
    text = sprintf('%.6g', double(value));
elseif isnumeric(value) || islogical(value)
    if isempty(value)
        text = '[]';
    else
        text = mat2str(double(value), 4);
    end
elseif iscellstr(value) || (isstring(value) && ~isscalar(value))
    text = strjoin(cellstr(string(value(:))).', ', ');
else
    text = sprintf('%s %s', mat2str(size(value)), class(value));
end

if numel(text) > maxLength
    text = [text(1:maxLength - 1), '…'];
end
end
