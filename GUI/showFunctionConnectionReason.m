function [reason, kind] = showFunctionConnectionReason(tree, functionName)
%SHOWFUNCTIONCONNECTIONREASON Tell why the selected function cannot follow the selected step.
%
%   [reason, kind] = showFunctionConnectionReason(tree, functionName)
%
%   When FUNCTIONNAME was greyed by applyFunctionConnectionCues, the reason
%   becomes the tooltip of TREE and is returned; otherwise the tooltip the
%   tree had before the cue is restored and REASON is ''. KIND says what
%   the reason is about: 'type' (the data type does not fit; the step
%   cannot be added) or 'layout' (the axes the step will give are not
%   accepted; advice only, the function can still be added after a
%   confirmation). It is '' when there is no reason.

reason = '';
kind = '';
if isempty(tree) || ~isvalid(tree) || ~isstruct(tree.UserData) || ~isfield(tree.UserData, 'cueKey')
    return
end
state = tree.UserData;
if ~isempty(state.reasons)
    idx = find(strcmp(cellfun(@(x) char(string(x)), {state.reasons.name}, ...
        'UniformOutput', false), char(string(functionName))), 1);
    if ~isempty(idx)
        reason = char(string(state.reasons(idx).reason));
        kind = 'type';
        if isfield(state.reasons, 'kind') && ~isempty(state.reasons(idx).kind)
            kind = char(string(state.reasons(idx).kind));
        end
    end
end
if isempty(reason)
    tree.Tooltip = state.baseTooltip;
else
    tree.Tooltip = reason;
end
end
