import matlab.engine, time
eng = matlab.engine.connect_matlab('scene')
code = r"""
clear overlay_efield_quiver overlay_vta_region makeMesoSlice colorcode_tracts_activation sample_efield_on_plane
out = '<OUT_DIR>\panels\';
if ~exist(out,'dir'), mkdir(out); end
rf = findobj(0,'Type','figure','-regexp','Name','Electrode-Scene'); rf = rf(1); ax = findobj(rf,'Type','axes'); ax = ax(1);
patpath = '<BIDS_ROOT>\sub-<SUBJECT>';
fd = '<DATA_ROOT>\Efields\EFields_SPM\postop_extracted\';
Code = '<SUBJECT>'; xLim = [-21 -4.5]; yLim = [-21 -4]; amp = 3;
red = [0.55 0.15 0.15]; grey = [0.25 0.25 0.25];
%% --- finer gamma/vmax fit on the reference colours (from calib_gamma) ---
tobs = [0.23 0.31 0.34 0.41 0.60 0.84 1.00 NaN 0.81 0.69]'; act2B = [2.2 3.7 4.7 5.8 8.3 14.5 22.4 26.6 17.1 9.9];
best = [inf 0 0]; for vm = 15:0.5:40, for g = 0.3:0.025:1.2, tp = min(1,(act2B(:)/vm).^g); e = mean((tp-tobs).^2,'omitnan'); if e < best(1), best = [e vm g]; end; end; end
fprintf('fine fit: vmax %.1f gamma %.3f rmse %.3f\n', best(2), best(3), sqrt(best(1)));
b30 = [inf 0]; for g = 0.3:0.025:1.2, tp = min(1,(act2B(:)/30).^g); e = mean((tp-tobs).^2,'omitnan'); if e < b30(1), b30 = [e g]; end; end
fprintf('best gamma at vmax 30: %.3f rmse %.3f\n', b30(2), sqrt(b30(1)));
VM = best(2); GM = best(3);
%% --- VTA % per segment (SPM postop checkpoint, 200 V/m, 3 mA) ---
Sv = load('<CAPSPAM_ROOT>\results\checkpoints\supp_vta_fibermax_spm_postop_reextract.mat'); ov = Sv.ov_post;
getvta = @(c) vta_segment_pct(Sv.fiberMaxAll{find(string(ov.Code)==Code & string(ov.Side)=="left" & string(ov.Contact)==string(c),1)}, amp, 1, 200)';
%% --- settings ---
SET = { 'bad_1B', '3', 'sub-<SUBJECT>_Contact3_Side2'; 'fav_1A', '2', 'sub-<SUBJECT>_Contact2_Side2' };
figPos = [760 79 1259 911]; res = 120;   % reference Fig_1B2.fig size; 1574 px wide export
for si = 1:size(SET,1)
    tag = SET{si,1}; cnum = SET{si,2}; ctag = SET{si,3};
    R = extract_site_activation(d, PAM, wPAM, s, Code, 'left', cnum, amp); act = R.act(:)';
    vta = getvta(cnum);
    fprintf('\n%s contact %s: PAM act (CSTd 1..10) %s\n          VTA%%             %s\n', tag, cnum, sprintf('%5.1f ', act), sprintf('%5.1f ', vta));
    cp = findobj(ax,'Type','Patch','Tag',ctag); cc = mean(cp.Vertices,1);
    lvl = str2double(cnum); if lvl >= 2 && lvl <= 4, others = 2:4; elseif lvl >= 5 && lvl <= 7, others = 5:7; else, others = lvl; end
    axc = zeros(1,3); for o = others, po = findobj(ax,'Type','Patch','Tag',sprintf('sub-<SUBJECT>_Contact%d_Side2', o)); axc = axc + mean(po.Vertices,1)/numel(others); end
    zA = axc(3);   % common plane through the centre of the active contact's level
    fprintf('  plane z = %.2f (contact centre), level axis [%.2f %.2f]\n', zA, axc(1:2));
    nii = sprintf('%ssub-%s_sim-4D_efield_model-ossdbs_hemi-L_desc-C%s.nii', fd, Code, cnum);
    F = sample_efield_on_plane(nii, patpath, zA, xLim, yLim, 0.25, amp);
    save([out 'F_' tag '.mat'], 'F', 'cc', 'axc', 'zA', 'act', 'vta');
    exl = @(x,y) hypot(x - axc(1), y - axc(2)) < 0.9;
    mopt = struct('ActiveContactTag', ctag, 'ActiveColor', red);
    % ---- panel 1: PAM activation colours + E-field arrows ----
    colorcode_tracts_activation(ax, act, VM, 0, 'apricot', GM);
    ax2 = makeMesoSlice(ax, zA, xLim, yLim, mopt); f2 = ax2.Parent; set(f2,'Units','pixels','Position',figPos,'Name',['Fig1 efield ' tag]);
    overlay_efield_quiver(ax2, F, struct('step',0.65,'mode','length','lenMax',0.55,'lenMin',0.18,'colorMode','single','color',grey,'minMag',15,'maxRadius',8,'centre',cc(1:2),'excludeMask',exl,'fade',true,'alphaMin',0.2,'headLen',0.45,'headWidth',0.22,'lineWidth',0.7));
    drawnow; exportgraphics(f2, [out 'Fig1_efield_' tag '.png'], 'Resolution', res); savefig(f2, [out 'Fig1_efield_' tag '.fig']);
    set(ax2,'Units','pixels'); fprintf('  efield panel axes position [%s]\n', num2str(round(ax2.Position)));
    % ---- panel 2: VTA % colours + filled 200 V/m region ----
    colorcode_tracts_activation(ax, vta, 100, 0, 'apricot', 1);
    ax3 = makeMesoSlice(ax, zA, xLim, yLim, mopt); f3 = ax3.Parent; set(f3,'Units','pixels','Position',figPos,'Name',['Fig1 vta ' tag]);
    overlay_vta_region(ax3, F, 200, struct('FaceColor', red, 'FaceAlpha', 0.2, 'LineWidth', 1.0));
    drawnow; exportgraphics(f3, [out 'Fig1_vta_' tag '.png'], 'Resolution', res); savefig(f3, [out 'Fig1_vta_' tag '.fig']);
    % restore PAM colours of the 2B setting in the scene
    colorcode_tracts_activation(ax, act2B, VM, 0, 'apricot', GM);
end
fprintf('all done (VM %.1f, GM %.3f)\n', VM, GM);
"""
t=time.time()
eng.eval(code, nargout=0); print('took %.0fs' % (time.time()-t))
