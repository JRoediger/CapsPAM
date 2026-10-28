"""Reopened Lead-DBS scene: add + name the left PLIC tracts, colour them by PAM activation
(calibrated mapping), draw the 200 V/m VTA of the chosen setting as a 3D isosurface,
highlight the active contact, add the level-1 cutting plane, hide the right hemisphere."""
import matlab.engine, time, sys
CONTACT = sys.argv[1] if len(sys.argv) > 1 else '3'     # '3' = 1B (unfavourable), '2' = 1A (favourable)
eng = matlab.engine.connect_matlab('scene')
sp = r"<OUT_DIR>"
code = r"""
addpath('SP'); run('<CAPSPAM_ROOT>\setupPath.m'); addpath('<EXTERNAL_ARCHIVE>');
Code = '<SUBJECT>'; amp = 3; cnum = 'CONTACT';
patpath = '<BIDS_ROOT>\sub-<SUBJECT>';
fd = '<DATA_ROOT>\Efields\EFields_SPM\postop_extracted\';
rf = findobj(0,'Type','figure','-regexp','Name','Electrode-Scene'); rf = rf(1); ax = findobj(rf,'Type','axes'); ax = ax(1);
set(0,'CurrentFigure',rf); set(rf,'CurrentAxes',ax); hold(ax,'on');
%% 1. tracts (once)
if isempty(findobj(ax,'Type','Patch','DisplayName','CSTd_1_left'))
    cdir = '<LEADDBS_ROOT>\connectomes\dMRI_MultiTract\PLIC_Sahin2026'; roman = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
    for seg = 1:10
        k = 11 - seg; T = load(fullfile(cdir, sprintf('Seg_%s_left.mat', roman{seg}))); fib = T.fibers; [~,~,ix] = unique(fib(:,4)); fibidx = accumarray(ix,1);
        h = ea_showfiber(fib(:,1:3), fibidx, [0.5 0.5 0.5], 1); set(h,'DisplayName',sprintf('CSTd_%d_left',k),'Tag',sprintf('CSTd_%d_left',k));
    end
    set(ax,'SortMethod','childorder'); fprintf('tracts added\n');
end
%% 2. data (once) and activation of the setting
if ~exist('wPAM','var') || ~exist('d','var') || ~istable(d)
    st = struct(); st.pth_clindata = '<DATA_ROOT>\Ephys\TMSi'; st.pth_pamdata = '<DATA_ROOT>\KB_processed\PAM';
    st.pamdata.CC = 4; st.pamdata.Diam_load = 2:10; st.pamdata.Diam_run = 2:10; st.pamdata.interp = 'linear';
    st.threshintp = true; st.threshcorrect = true; st.applypca = true; st.ncomp = 4; st.SEtype = {"Kapsel","(Kapsel)"}; st.useemg = false; st.train = 2; st.n.intra = 5054; st.n.post = 2576;
    st.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];
    s = definemdlfm(setfield(st,'test',0)); [d, PAMload, ov] = loadpamdata(s); [PAM, s] = interpPAMdata(PAMload, s); PAM = reshape(PAM, [], s.pamdata.nrun)'; wPAM = ApplyDiamWeightPAM(PAM, s);
    fprintf('data loaded\n');
end
R = extract_site_activation(d, PAM, wPAM, s, Code, 'left', cnum, amp);
fprintf('contact %s @ %g mA: PAM activation CSTd 1..10 = %s\n', cnum, amp, sprintf('%.1f ', R.act));
colorcode_tracts_activation(ax, R.act, 20.5, 0, 'apricot', 0.65);           % calibrated Fig. 1 mapping
tr = arrayfun(@(k) findobj(ax,'Type','Patch','DisplayName',sprintf('CSTd_%d_left',k)), 1:10);
set(tr,'FaceAlpha',0.85,'EdgeColor','none','FaceLighting','gouraud','SpecularStrength',0.08,'DiffuseStrength',0.65,'AmbientStrength',0.30);
%% 3. scene styling: STN, hide right hemisphere, plane through level 1, active contact red
setdefaultsetting_efield(ax, 1, false);
H = findobj(ax, '-not', 'Type', 'axes');
for h = H'
    try
        if isprop(h,'Vertices') && ~isempty(h.Vertices), mx = mean(h.Vertices(:,1)); elseif isprop(h,'XData') && ~isempty(h.XData), mx = mean(h.XData(:),'omitnan'); else, continue; end
        if mx > 0, h.Visible = 'off'; end
    catch, end
end
P = findobj(ax,'Type','Patch'); tg = arrayfun(@(p) string(p.Tag), P);
set(P(contains(tg,'_Contact') & contains(tg,'_Side2')), 'FaceColor', [0.45 0.45 0.45]);
cp = findobj(P, 'Tag', sprintf('sub-%s_Contact%s_Side2', Code, cnum)); set(cp, 'FaceColor', [0.55 0.15 0.15]); cc = mean(cp.Vertices,1);
lvl = str2double(cnum); if lvl >= 2 && lvl <= 4, others = 2:4; elseif lvl >= 5 && lvl <= 7, others = 5:7; else, others = lvl; end
axc = zeros(1,3); for o = others, po = findobj(P,'Tag',sprintf('sub-%s_Contact%d_Side2', Code, o)); axc = axc + mean(po.Vertices,1)/numel(others); end
delete(findobj(ax,'DisplayName','SlicePlane'));
addSlicePlane(ax, axc(3), [-21 -4.5], [-21 -4], struct('FaceColor',[0.85 0.85 0.85],'FaceAlpha',0.2,'EdgeColor',[0.5 0.5 0.5],'LineWidth',0.8));
%% 4. VTA isosurface (|E| >= 200 V/m at amp) on an MNI grid
nii = sprintf('%ssub-%s_sim-4D_efield_model-ossdbs_hemi-L_desc-C%s.nii', fd, Code, cnum);
t0 = tic; V = sample_efield_volume(nii, patpath, cc, 7, 0.4, amp); fprintf('volume sampled in %.0f s, max %.0f V/m\n', toc(t0), max(V.mag(:),[],'omitnan'));
delete(findobj(ax,'Tag','VTA200'));
m = V.mag; m(isnan(m)) = 0;
fv = isosurface(V.X, V.Y, V.Z, smooth3(m, 'gaussian', 3), 200);
hv = patch(ax, fv, 'FaceColor', [0.55 0.15 0.15], 'FaceAlpha', 0.35, 'EdgeColor', 'none', 'Tag', 'VTA200', 'DisplayName', 'VTA200', 'FaceLighting', 'gouraud', 'SpecularStrength', 0.2, 'AmbientStrength', 0.4);
isonormals(V.X, V.Y, V.Z, smooth3(m, 'gaussian', 3), hv);
vol = nnz(m >= 200) * V.spacing^3; fprintf('VTA volume %.1f mm^3 (%d faces)\n', vol, size(fv.faces,1));
%% 5. camera
tgt = [-12.5 -14.5 -7.5]; dv = [-90 -430 200]/norm([-90 -430 200]);
set(ax,'Projection','perspective','CameraTarget',tgt,'CameraPosition',tgt + 130*dv,'CameraViewAngle',16,'CameraUpVector',[0 0 1]); drawnow;
fprintf('done\n');
""".replace('SP', sp).replace('CONTACT', CONTACT)
t = time.time(); eng.eval(code, nargout=0); print('took %.0fs' % (time.time()-t))
