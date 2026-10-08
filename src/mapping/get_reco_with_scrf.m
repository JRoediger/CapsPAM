function reco = get_reco_with_scrf(code, lokas_root, bids_root)
% GET_RECO_WITH_SCRF  Load a patient's Lead-DBS reconstruction, preferring
% whichever source (classic Lokas folder or BIDS derivatives backup) has a
% populated reco.scrf.coords_mm (brainshift-corrected native space) block.
%
%   reco = get_reco_with_scrf(code, lokas_root, bids_root)
%
%   code       - patient pseudonymized code (string/char)
%   lokas_root - classic Lead-DBS folder root
%                (e.g. F:\IC-PAM\OGER_Analyse\Data\Imaging\Lokas)
%   bids_root  - BIDS derivatives/leaddbs root
%                (e.g. G:\ICPAMv3backup\derivatives\leaddbs)
%
%   Some classic per-patient reconstructions predate brainshift correction
%   being saved and lack reco.scrf entirely; the BIDS backup was reprocessed
%   with a newer Lead-DBS version and has it for some (not all) of those
%   patients. Tries Lokas first (most patients only exist there), falls
%   back to BIDS if Lokas is missing/lacks scrf, and as a last resort
%   returns whichever reconstruction was found even without scrf (caller
%   must check isfield(reco,'scrf') && isfield(reco.scrf,'coords_mm')).
%   Returns [] if neither source has this patient at all.

code = string(code);
reco = [];

lokasFile = fullfile(lokas_root, code, 'ea_reconstruction.mat');
bidsFile  = fullfile(bids_root, "sub-" + code, "reconstruction", "sub-" + code + "_desc-reconstruction.mat");

hasScrf = @(r) isfield(r, 'scrf') && isfield(r.scrf, 'coords_mm');

if isfile(lokasFile)
    r = load(lokasFile);
    if hasScrf(r.reco)
        reco = r.reco;
        return
    end
end
if isfile(bidsFile)
    r = load(bidsFile);
    if hasScrf(r.reco)
        reco = r.reco;
        return
    end
end
% Neither source has a usable scrf -- return whichever exists anyway so
% the caller can decide (e.g. report as unmatched) rather than erroring.
if isfile(lokasFile)
    r = load(lokasFile);
    reco = r.reco;
elseif isfile(bidsFile)
    r = load(bidsFile);
    reco = r.reco;
end
end
