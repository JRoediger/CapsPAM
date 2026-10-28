function prepare_suppfig2_scene(ax)
% prepare_suppfig2_scene  Style the current Lead-DBS MNI scene for Suppl. Fig. 2.
%
%   prepare_suppfig2_scene()    styles the current axes (gca)
%   prepare_suppfig2_scene(ax)  styles the specified axes handle
%
%   - Hides every Patch whose name does not start with "STN" (GPi, GPe, RN,
%     PLIC/CSTd fiber bundles, and any other atlas clutter).  Patches are
%     set to Visible='off' — reversible with
%         set(findobj(ax,'Type','Patch'),'Visible','on')
%   - Recolours STN left/right with the aubergine tone used in
%     src/figures/makeMesoSlice.m cross-sections: [0.45 0.20 0.40],
%     FaceAlpha = 0.20 (slightly firmer than the 0.18 used in 2D).
%   - Image / slice objects (the MNI backdrop) are left untouched.
%
%   Call once after opening the Lead-DBS scene, before/after the scatter
%   scripts.

if nargin < 1 || isempty(ax), ax = gca; end

aubergine = [0.45 0.20 0.40];
stn_alpha = 0.20;
% Whitelist by EXACT name — only the whole-STN patches, not the DISTAL
% sub-segments (STN_*_Motor / _Associative / _Limbic).  Same convention as
% makeMesoSlice.m.
keep_names = ["STN_left", "STN_right", "STN"];

Patches = findobj(ax, 'Type', 'Patch');

n_hidden = 0;  n_stn = 0;
for i = 1:numel(Patches)
    p = Patches(i);
    name = string(p.DisplayName);
    if name == "", name = string(p.Tag); end

    if any(name == keep_names)
        set(p, 'FaceColor', aubergine, ...
               'EdgeColor', aubergine * 0.6, ...
               'FaceAlpha', stn_alpha, ...
               'EdgeAlpha', 0.25, ...
               'Visible',   'on');
        n_stn = n_stn + 1;
    else
        p.Visible = 'off';
        n_hidden = n_hidden + 1;
    end
end

fprintf('prepare_suppfig2_scene: kept %d STN patches, hid %d others.\n', n_stn, n_hidden);
end
