% supp_table2_dysarth_update.m
%
% One-shot update: recompute the Supplementary-Table-2 dysarthria row with
% the corrected "Dysarthrie_any" endpoint (any dysarthria observation is a
% SE event, threshold = min(limiting, non-limiting) whenever non-limiting
% was dysarthria).  Reuses the cached primary / EMG / intraop-only /
% postop-only / mixed-effects variants from supp_table2_sensitivity.m so
% only the single variant that changed gets re-run.
%
% Outputs
%   results/supp_table2/supp_table2_sensitivity.xlsx                (updated)
%   results/supp_table2/stats_cache.mat                             (updated)
%   results/supp_table2/supp_dysarthria_sensitivity_validation.xlsx (before / after diffs)

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

outDir    = fullfile(repoRoot, 'results', 'supp_table2');
cacheFile = fullfile(outDir, 'stats_cache.mat');
assert(exist(cacheFile,'file')==2, 'Cache not found — run supp_table2_sensitivity.m first.');

%% 1. Shared settings (identical to supp_table2_sensitivity.m)
DATA_ROOT              = 'F:\IC-PAM\OGER_Analyse\Data';
base.pth_clindata      = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata       = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC        = 4;
base.pamdata.Diam_load = 2:10;
base.pamdata.Diam_run  = 2:10;
base.pamdata.interp    = 'linear';
base.threshintp        = true;
base.threshcorrect     = true;
base.applypca          = true;
base.ncomp             = 4;
base.n.intra           = 5054;
base.n.post            = 2576;
base.mdl.predictor     = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

SEtype_old = {"Kapsel","(Kapsel)","Dysarthrie"};
SEtype_new = {"Kapsel","(Kapsel)","Dysarthrie_any"};

%% 2. Validation: load postop overview with OLD and NEW endpoint definitions
fprintf('\n--- Validation: loading postop data under OLD and NEW endpoint ---\n');
data_old = load_pam_data(base, false, SEtype_old);
data_new = load_pam_data(base, false, SEtype_new);

ov_old = data_old.ov;  ov_new = data_new.ov;
assert(height(ov_old) == height(ov_new) && ...
       all(ov_old.Code == ov_new.Code) && ...
       all(ov_old.Side == ov_new.Side) && ...
       all(ov_old.Contact == ov_new.Contact), ...
       'Overview row alignment broken between old and new loads');

is_postop = ov_old.cond == 1;
thr_old   = ov_old.ClinAny;   % continuous threshold (mA), NaN if none
thr_new   = ov_new.ClinAny;

diff_idx   = is_postop & ( (isnan(thr_old) & ~isnan(thr_new)) | ...
                           (~isnan(thr_old) & isnan(thr_new)) | ...
                           (~isnan(thr_old) & ~isnan(thr_new) & abs(thr_old-thr_new) > 1e-9) );
n_changed  = sum(diff_idx);
fprintf('  Postop contacts: %d total, %d with threshold change\n', ...
        sum(is_postop), n_changed);

% Full diff table (for audit)
diffT = table(ov_old.Code(diff_idx), string(ov_old.Side(diff_idx)), ...
              ov_old.Contact(diff_idx), thr_old(diff_idx), thr_new(diff_idx), ...
    'VariableNames', {'patient','side','contact','threshold_old_mA','threshold_new_mA'});
diffT.delta_mA  = diffT.threshold_new_mA - diffT.threshold_old_mA;
diffT.direction = repmat("unchanged", height(diffT), 1);
diffT.direction(diffT.delta_mA < 0) = "lower";
diffT.direction(diffT.delta_mA > 0) = "higher";
diffT.direction(isnan(diffT.threshold_old_mA) & ~isnan(diffT.threshold_new_mA)) = "newly_included";
diffT.direction(~isnan(diffT.threshold_old_mA) & isnan(diffT.threshold_new_mA)) = "newly_excluded";

fprintf('  Change directions: lower=%d, higher=%d, newly_included=%d, newly_excluded=%d\n', ...
        sum(diffT.direction=="lower"), sum(diffT.direction=="higher"), ...
        sum(diffT.direction=="newly_included"), sum(diffT.direction=="newly_excluded"));

% Console: 5 examples (prefer "lower" because that's the intended shift)
idx_lower = find(diffT.direction == "lower");
n_show    = min(5, numel(idx_lower));
if n_show < 5
    % pad with any other change directions to always show 5 rows
    other = find(diffT.direction ~= "lower");
    idx_show = [idx_lower(:); other(1:min(5-n_show, numel(other)))];
else
    idx_show = idx_lower(1:5);
end
show5 = diffT(idx_show, :);
fprintf('\n--- 5 example contacts: before / after ---\n');
disp(show5);

% Write full validation xlsx (not just 5 — include every changed contact)
validation_xlsx = fullfile(outDir, 'supp_dysarthria_sensitivity_validation.xlsx');
if exist(validation_xlsx,'file'), delete(validation_xlsx); end
writetable(diffT, validation_xlsx);
fprintf('Wrote %s (%d rows, all threshold changes)\n', validation_xlsx, height(diffT));

%% 3. Recompute ONLY the dysarthria variant with the corrected endpoint
fprintf('\n--- Re-running LOOCV for corrected dysarthria variant ---\n');
fprintf('  (primary / EMG / intraop-only / postop-only / mixed remain cached)\n');
new_dysarth = run_variant(data_new, base, 'train', 2, 'arms', [0 1]);

%% 4. Update cache
load(cacheFile, 'results');
results.dysarthria = new_dysarth;
save(cacheFile, 'results', '-v7.3');
fprintf('Updated cache: %s\n', cacheFile);

%% 5. Rewrite supp_table2_sensitivity.xlsx from cache
fprintf('\n--- Rewriting Supplementary Table 2 ---\n');
variants = {'primary','emg','intraop_only','postop_only','dysarthria'};
labels   = {'Primary model (clinical thresholds)', ...
            'EMG-derived thresholds', ...
            'Intraop-only model', ...
            'Postop-only model', ...
            'Dysarthria-extended endpoint (any occurrence)'};
rows = cell(numel(variants), 1);
for i = 1:numel(variants)
    r = results.(variants{i});
    rows{i} = {labels{i}, r.n_intraop, r.n_postop, ...
               r.AUC_intraop, r.AUC_postop, r.COD_intraop, r.COD_postop, ...
               r.MAE_intraop, r.MAE_postop};
end
T = cell2table(vertcat(rows{:}), 'VariableNames', ...
    {'Model_variant','n_sites_intraop','n_contacts_postop', ...
     'AUC_intraop','AUC_postop','COD_intraop','COD_postop', ...
     'MAE_intraop','MAE_postop'});
for c = {'AUC_intraop','AUC_postop','COD_intraop','COD_postop','MAE_intraop','MAE_postop'}
    T.(c{1}) = round(T.(c{1}), 3);
end
disp(T);

xlsxPath = fullfile(outDir, 'supp_table2_sensitivity.xlsx');
if exist(xlsxPath, 'file'), delete(xlsxPath); end
writetable(T, xlsxPath);
fprintf('Wrote %s\n', xlsxPath);

%% 6. Sanity checks
fprintf('\n--- Sanity checks ---\n');
if new_dysarth.n_postop ~= 176
    warning('Postop contact count is %d, expected 176', new_dysarth.n_postop);
else
    fprintf('  n_contacts_postop = 176 ✓\n');
end
fprintf('  Intraop metrics unchanged? AUC diff vs primary = %.4f\n', ...
        abs(new_dysarth.AUC_intraop - results.primary.AUC_intraop));
fprintf('  Postop COD changed from 36.478 (old) to %.3f (new)\n', new_dysarth.COD_postop);


%% ── Local helpers (trimmed copy of supp_table2_sensitivity helpers) ───────

function data = load_pam_data(base, useemg, SEtype)
s = base;
s.useemg = useemg;
s.SEtype = SEtype;
s.train  = 2;
s        = definemdlfm(setfield(s, 'test', 0)); %#ok<SFLD>
[d, PAMload, ov]   = loadpamdata(s);
[PAM, s]           = interpPAMdata(PAMload, s);
PAM                = reshape(PAM, [], s.pamdata.nrun)';
wPAM               = ApplyDiamWeightPAM(PAM, s);
data.d    = d;    data.ov = ov;   data.wPAM = wPAM;   data.s = s;
end


function r = run_variant(data, base, varargin) %#ok<INUSL>
p = inputParser;
addParameter(p, 'train', 2);
addParameter(p, 'arms',  [0 1]);
addParameter(p, 'random_code', false);
parse(p, varargin{:});
train_val   = p.Results.train;
arms        = p.Results.arms;
random_code = p.Results.random_code;

r = struct('n_intraop', sum(data.d.cond == 0) / 14, ...
           'n_postop',  sum(data.d.cond == 1) / 14, ...
           'AUC_intraop', NaN, 'AUC_postop', NaN, ...
           'COD_intraop', NaN, 'COD_postop', NaN, ...
           'MAE_intraop', NaN, 'MAE_postop', NaN);

for test_val = arms(:)'
    s = data.s;
    s.train = train_val;
    s.test  = test_val;
    s       = definemdlfm(s);
    if random_code
        s.fm = [s.fm, ' + (1|Code)'];
    end
    d_iter  = data.d;   ov_iter = data.ov;
    rng(42, 'twister');
    t0 = tic;
    fprintf('  test=%d ... ', test_val);
    [d_iter, ov_iter, ~, ~] = run_looAnalysis(d_iter, ov_iter, s, data.wPAM);
    [stats, ~, ~] = mdl_stats(d_iter, ov_iter, s);
    if test_val == 0
        r.AUC_postop = stats.AUC; r.COD_postop = stats.R2*100; r.MAE_postop = stats.MAE;
    else
        r.AUC_intraop = stats.AUC; r.COD_intraop = stats.R2*100; r.MAE_intraop = stats.MAE;
    end
    fprintf('AUC=%.3f COD=%.1f%% MAE=%.2f  [%.1fs]\n', ...
            stats.AUC, stats.R2*100, stats.MAE, toc(t0));
end
end
