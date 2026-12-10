function menu = attachFunctionDocMenu(uiFigure, node, funcName, info)
%ATTACHFUNCTIONDOCMENU Give a function's tree node an "Open documentation" context menu.
%
%   menu = attachFunctionDocMenu(uiFigure, node, funcName, info)
%
%   A function that declares an online documentation page
%   (PipelineManager.setDocPage, info.docPage) gets a context menu with
%   "Open documentation", which shows the page in the Function help window
%   (openFunctionHelpWindow). A function without a page gets no menu, so no
%   documentation is offered for it. Each node has its own menu because a
%   right click does not necessarily select the node it is on. When a menu is
%   attached, the tree's tooltip tells the user to right-click.
%
%   The menu is a child of UIFIGURE with Tag 'FunctionDocMenu'; the caller
%   deletes the previous ones when it rebuilds the tree. MENU is [] when the
%   function declares no page.

menu = [];
if isempty(PipelineManager.docUrl(info))
    return
end
funcName = char(string(funcName));
docPage = char(string(info.docPage));
menu = uicontextmenu(uiFigure, 'Tag', 'FunctionDocMenu');
uimenu(menu, 'Text', 'Open documentation', ...
    'MenuSelectedFcn', @(~, ~) openFunctionHelpWindow(funcName, docPage, uiFigure));
node.ContextMenu = menu;

% A node has no tooltip of its own, so the hint is the tree's tooltip: a
% context menu is not discoverable otherwise.
tree = ancestor(node, 'uitree');
if ~isempty(tree)
    tree.Tooltip = ['Right-click a function and choose "Open documentation" ' ...
        'to read its documentation page.'];
end
end
