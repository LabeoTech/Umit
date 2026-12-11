function applyFunctionConnectionCues(tree, reasons)
%APPLYFUNCTIONCONNECTIONCUES Grey out the functions that cannot follow the selected step.
%
%   applyFunctionConnectionCues(tree, reasons)
%
%   TREE is the function tree of PipelineManagerTool (uitree whose function
%   nodes carry NodeData with kind 'function' and the function name).
%   REASONS is the struct array of PipelineManager.functionConnectionReasons
%   (fields name and reason); pass an empty struct array to clear the cue.
%   A listed function is shown in grey. A tree node has no tooltip of its
%   own, so the reason is shown as the tree's tooltip while that function is
%   selected (see showFunctionConnectionReason). The functions stay
%   selectable: the cue only informs.
%
%   The tree's UserData holds the current cue (a struct with the reasons and
%   the tooltip the tree had before), so the same set is not restyled twice.

if isempty(tree) || ~isvalid(tree)
    return
end

names = {};
if ~isempty(reasons)
    names = cellfun(@(x) char(string(x)), {reasons.name}, 'UniformOutput', false);
end
key = strjoin(sort(names), '|');

state = struct('cueKey', '', 'reasons', struct('name', {}, 'reason', {}), 'baseTooltip', tree.Tooltip);
if isstruct(tree.UserData) && isfield(tree.UserData, 'cueKey')
    state = tree.UserData;
end
if strcmp(state.cueKey, key) && ~isempty(tree.Children) && ~iNeedsRestyle(tree, names)
    state.reasons = reasons;
    tree.UserData = state;
    return
end

tree.Tooltip = state.baseTooltip;
removeStyle(tree);
if ~isempty(names)
    grey = uistyle('FontColor', [0.55 0.55 0.55]);
    nodes = iFunctionNodes(tree);
    for k = 1:numel(nodes)
        data = nodes(k).NodeData;
        if ismember(char(string(data.name)), names)
            addStyle(tree, grey, 'node', nodes(k));
        end
    end
end
state.cueKey = key;
state.reasons = reasons;
tree.UserData = state;
end

function tf = iNeedsRestyle(tree, names)
%INEEDSRESTYLE True when the styles no longer match the tree.
%   Rebuilding the tree deletes its nodes but leaves their style rows, so a
%   style that points to a deleted node, or fewer styled nodes than listed
%   functions in the tree, means the nodes must be styled again.
tf = false;
if isempty(names)
    return
end
cfg = tree.StyleConfigurations;
nStyled = 0;
for k = 1:height(cfg)
    targets = cfg.TargetIndex{k};
    if any(~isvalid(targets))
        tf = true;
        return
    end
    nStyled = nStyled + numel(targets);
end
nListed = 0;
nodes = iFunctionNodes(tree);
for k = 1:numel(nodes)
    nListed = nListed + ismember(char(string(nodes(k).NodeData.name)), names);
end
tf = nStyled ~= nListed;
end

function nodes = iFunctionNodes(parent)
%IFUNCTIONNODES All function nodes below PARENT (tree or node).
nodes = gobjects(0);
children = parent.Children;
for k = 1:numel(children)
    data = children(k).NodeData;
    if isstruct(data) && isfield(data, 'kind') && strcmp(data.kind, 'function') && isfield(data, 'name')
        nodes(end+1) = children(k); %#ok<AGROW>
    end
    if ~isempty(children(k).Children)
        nodes = [nodes, iFunctionNodes(children(k))]; %#ok<AGROW>
    end
end
end
