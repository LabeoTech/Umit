function menu = attachFunctionDocMenu(uiFigure, node, funcName, info)
%ATTACHFUNCTIONDOCMENU Give a function's tree node a context menu to read about it.
%
%   menu = attachFunctionDocMenu(uiFigure, node, funcName, info)
%
%   A function that declares an online documentation page
%   (PipelineManager.setDocPage, info.docPage) gets a context menu with
%   "Open documentation", which shows the page in the Function help window
%   (openFunctionHelpWindow). A function without a page but with a
%   pipelineInfo description gets "Show description", which shows that
%   description in the same window. A function with neither gets no menu.
%   Each node has its own menu because a right click does not necessarily
%   select the node it is on. When a menu is attached, the tree's tooltip
%   tells the user to right-click.
%
%   The menu is a child of UIFIGURE with Tag 'FunctionDocMenu'; the caller
%   deletes the previous ones when it rebuilds the tree. MENU is [] when the
%   function has neither a page nor a description.

menu = [];
funcName = char(string(funcName));
hasPage = ~isempty(PipelineManager.docUrl(info));
description = '';
if isstruct(info) && isscalar(info) && isfield(info, 'description') && ~isempty(info.description)
    description = strtrim(char(string(info.description)));
end
if ~hasPage && isempty(description)
    return
end

menu = uicontextmenu(uiFigure, 'Tag', 'FunctionDocMenu');
if hasPage
    docPage = char(string(info.docPage));
    uimenu(menu, 'Text', 'Open documentation', ...
        'MenuSelectedFcn', @(~, ~) openFunctionHelpWindow(funcName, docPage, uiFigure));
else
    uimenu(menu, 'Text', 'Show description', ...
        'MenuSelectedFcn', @(~, ~) openFunctionHelpWindow(funcName, '', uiFigure, ...
        'Description', description));
end
node.ContextMenu = menu;

% A node has no tooltip of its own, so the hint is the tree's tooltip: a
% context menu is not discoverable otherwise.
tree = ancestor(node, 'uitree');
if ~isempty(tree)
    tree.Tooltip = ['Right-click a function to read its documentation page, or its ' ...
        'description when it has no page.'];
end
end
