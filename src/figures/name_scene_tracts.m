function T = name_scene_tracts(resultfig)
% name_scene_tracts  Give the PLIC tract patches in a Lead-DBS scene the
% DisplayName / Tag that colorcode_tracts_* and makeMesoSlice expect.
%
%   T = name_scene_tracts(resultfig)
%
% Lead-DBS stores every added tract in getappdata(resultfig,'AL'): AL.FTS{k}
% is the patch handle, AL.FTSNAMES{k} the file name without extension.  Files
% from the PLIC_Sahin2026 connectome are called Seg_<I..X>_<left|right>, the
% original Fig. 1 scene used CSTd_<1..10>_<side> with CSTd_k == Seg_(11-k)
% (Seg_X == CSTd_1, verified byte-identical).  This function sets
% DisplayName and Tag to the CSTd convention for both naming schemes and
% returns a table of what it found.  It also switches the axes to
% SortMethod 'childorder', which makes redraws of many transparent patches
% much faster.

if nargin < 1 || isempty(resultfig), resultfig = gcf; end
AL = getappdata(resultfig, 'AL');
if isempty(AL) || ~isfield(AL, 'FTS') || isempty(AL.FTS)
    error('No tracts stored in this figure (getappdata(fig,''AL'') is empty). Drop the tract files into the scene first.');
end
roman = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
rows = {};
for k = 1:numel(AL.FTS)
    h = AL.FTS{k}; nm = AL.FTSNAMES{k};
    if ~all(isgraphics(h)), continue; end
    tok = regexp(nm, '^Seg_([IVX]+)_(left|right)$', 'tokens', 'once');
    if ~isempty(tok)
        seg = find(strcmp(roman, tok{1})); kk = 11 - seg; side = tok{2};
    else
        tok = regexp(nm, '^CSTd_(\d+)_(left|right)$', 'tokens', 'once');
        if isempty(tok), rows(end+1, :) = {nm, '', NaN, NaN, numel(h)}; continue; end %#ok<AGROW>
        kk = str2double(tok{1}); seg = 11 - kk; side = tok{2};
    end
    newname = sprintf('CSTd_%d_%s', kk, side);
    set(h, 'DisplayName', newname, 'Tag', newname);
    nv = sum(arrayfun(@(p) size(p.Vertices, 1), h));
    rows(end+1, :) = {nm, newname, seg, kk, nv}; %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'file', 'DisplayName', 'segment_I_to_X', 'CSTd_k', 'vertices'});
ax = findobj(resultfig, 'Type', 'axes'); set(ax, 'SortMethod', 'childorder');
disp(T);
end
