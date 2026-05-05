function datpost = addclindata_post(datpost, settings)
% addclindata_post  Annotate postop table with clinical side-effect thresholds.
%
%   Loads the CRF Excel for each patient via TMSiAnalysis_loadclindata, matches
%   contacts by hemisphere and contact number, and writes ClinDouble, ClinAny,
%   Type_lim, and Type_nonlim into datpost.
%
%   ── CRF structure ────────────────────────────────────────────────────
%   Each patient has one CRF Excel file (CRF_<patientID>.xlsx, HFS sheet).
%   TMSiAnalysis_loadclindata returns a table with one row per hemisphere×contact
%   combination, containing:
%     Hemisphere          categorical: 'left' / 'right'
%     Contact             integer: 1–8
%     Type                string: SE type at threshold (e.g. 'Kapsel', 'Sensory')
%     Type_nonLimiting    string: other SE types observed but not threshold-limiting
%     mA_thresh_clinany   threshold amplitude [mA] — first amplitude where SE appears
%     mA_max              highest amplitude tested without SE [mA] (when no SE found)
%
%   ── Kapsel filtering (settings.SEtype) ───────────────────────────────
%   Only side effects of the types in settings.SEtype are treated as the
%   limiting outcome.  In the paper, only {"Kapsel", "(Kapsel)"} are used —
%   these correspond to internal capsule side effects (motor, speech, facial).
%   Other SE types (e.g. sensory, psychiatric) are not limiting for IC targeting
%   and are assigned NaN threshold, making those rows uninformative for the model.
%
%   ── EMG vs. clinical thresholds (settings.useemg) ────────────────────
%   With settings.useemg = true, the EMG-derived threshold
%   (clindata.mA_thresh_EMG_HFSany) replaces the clinically observed threshold.
%   The EMG threshold is the amplitude at which the HFS response first exceeds
%   baseline by a fixed criterion (Suppl. Text 1 of the paper describes the
%   acquisition and offline processing pipeline).  EMG thresholds are not
%   filtered by SEtype — they are always motor-related by construction — and
%   Type_lim / Type_nonlim are left empty.  Default (flag absent) is clinical
%   thresholds, matching the paper.
%
%   ── ClinAny encoding ─────────────────────────────────────────────────
%   For contacts where a Kapsel threshold was recorded:
%     ClinDouble = thresh - 0.05   (shift ensures ClinAny=1 at the threshold bin)
%     ClinAny(k) = 1 if Amplitude(k) >= thresh - 0.01 (SE present at/above thresh)
%                  0 otherwise
%   The small offsets (0.01, 0.05) account for floating-point bin boundaries
%   so that the threshold amplitude itself falls in the ClinAny=1 group.
%
%   For contacts where no SE was found up to mA_max:
%     ClinDouble = NaN (no threshold available)
%     ClinAny(k) = 0 if Amplitude(k) <  mA_max   (tested, no SE)
%                  NaN if Amplitude(k) >= mA_max  (not tested — treated as missing)
%
%   ── Error handling ───────────────────────────────────────────────────
%   If the CRF file is missing or unreadable, a warning is issued and the
%   patient's rows retain ClinAny=NaN (excluded from analysis by loadpamdata).

datpost.ClinAny(:) = nan;

allpats = string(unique(datpost.Code, 'stable'));
hems    = categorical({'right', 'left'});
seTypes = string(settings.SEtype);   % convert once for ismember compatibility
seTypes = seTypes(:)';               % force row so horz concat below works
useemg  = isfield(settings, 'useemg') && settings.useemg;

% "Dysarthrie_any" is a sentinel inside SEtype that treats ANY dysarthria
% observation (limiting or non-limiting) as a side-effect event.  When
% active, the per-contact threshold is min(limiting, non-limiting) whenever
% the non-limiting SE was dysarthria, and mA_nonLimiting is used as the
% threshold when dysarthria was observed non-limiting on a contact whose
% limiting SE is not otherwise in seTypes (e.g. Paresthesien-limiting,
% dysarthria-non-limiting).  This corrects for the acquisition practice
% of ignoring mild dysarthria to continue ramping to the motor threshold.
dysarth_any = any(seTypes == "Dysarthrie_any");
if dysarth_any
    % Replace sentinel with the real type string so the ismember check
    % below still picks up dose-limiting dysarthria.
    seTypes = [seTypes(seTypes ~= "Dysarthrie_any"), "Dysarthrie"];
end

for i = 1:length(allpats)
    patient = allpats{i};
    try
        clindata = TMSiAnalysis_loadclindata(patient, settings.pth_clindata);

        for side = 1:2
            for cont = 1:8
                row = clindata.Hemisphere == hems(side) & clindata.Contact == cont;
                threshtype    = string(clindata.Type(row));
                threshtype_nl = string(clindata.Type_nonLimiting(row));
                mA_max        = clindata.mA_max(row);
                mA_nl         = clindata.mA_nonLimiting(row);

                if useemg
                    % EMG-derived threshold: always motor, no SEtype filter.
                    thresh = clindata.mA_thresh_EMG_HFSany(row);
                elseif seTypes(1) == "all" || ismember(threshtype, seTypes)
                    % Clinical threshold, restricted to SEtype.
                    thresh = clindata.mA_thresh_clinany(row);
                    % Dysarthrie_any: if dysarthria was observed non-limiting
                    % at a LOWER amplitude than the limiting SE, shift the
                    % threshold down to the dysarthria amplitude.
                    if dysarth_any && threshtype_nl == "Dysarthrie" && ~isnan(mA_nl)
                        thresh = min(thresh, mA_nl);
                    end
                elseif dysarth_any && threshtype_nl == "Dysarthrie" && ~isnan(mA_nl)
                    % Limiting SE type is outside seTypes (e.g. Paresthesien),
                    % but dysarthria was observed non-limiting — treat the
                    % non-limiting dysarthria threshold as the contact's
                    % threshold so the contact is no longer discarded.
                    thresh = mA_nl;
                else
                    thresh = nan;
                end

                ind = datpost.Code == patient & datpost.Side == hems(side) & ...
                      datpost.Contact == categorical(cont);

                % ClinDouble: continuous threshold slightly below the recorded
                % value to place the threshold midpoint inside the 0.5 mA bin.
                datpost.ClinDouble(ind) = thresh - 0.05;

                if ~isnan(thresh)
                    % Binary outcome: 1 at and above threshold, 0 below.
                    datpost.ClinAny(ind) = double(datpost.Amplitude(ind) >= thresh - 0.01);
                else
                    % No threshold found: amplitudes up to mA_max are labelled 0
                    % (no SE observed); anything above mA_max is NaN (not tested).
                    clintmp = double(datpost.Amplitude(ind) >= mA_max - 0.01);
                    clintmp(clintmp == 1) = nan;
                    datpost.ClinAny(ind) = clintmp;
                end

                if useemg
                    datpost.Type_lim(ind)    = "";
                    datpost.Type_nonlim(ind) = "";
                else
                    datpost.Type_lim(ind)    = threshtype;
                    datpost.Type_nonlim(ind) = string(clindata.Type_nonLimiting(row));
                end
            end
        end
    catch ME
        warning('addclindata_post: loading clinical data failed for %s — %s', patient, ME.message);
    end
end
end
