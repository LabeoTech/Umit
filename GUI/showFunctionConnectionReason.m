function reason = showFunctionConnectionReason(tree, functionName)
%SHOWFUNCTIONCONNECTIONREASON Tell why the selected function cannot follow the selected step.
%
%   reason = showFunctionConnectionReason(tree, functionName)
%
%   When FUNCTIONNAME was greyed by applyFunctionConnectionCues, the reason
%   becomes the tooltip of TREE and is returned; otherwise the tooltip the
%   tree had before the cue is restored and REASON is ''.

reason = '';
if isempty(tree) || ~isvalid(tree) || ~isstruct(tree.UserData) || ~isfield(tree.UserData, 'cueKey')
    return
end
state = tree.UserData;
if ~isempty(state.reasons)
    idx = find(strcmp(cellfun(@(x) char(string(x)), {state.reasons.name}, ...
        'UniformOutput', false), char(string(functionName))), 1);
    if ~isempty(idx)
        reason = char(string(state.reasons(idx).reason));
    end
end
if isempty(reason)
    tree.Tooltip = state.baseTooltip;
else
    tree.Tooltip = reason;
end
end
