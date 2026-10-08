function pct = vta_segment_pct(fiber_max, amp_mA, ref_mA, threshold_Vmm)
% VTA_SEGMENT_PCT  VTA-based percent fibre activation per PLIC segment at a
% given stimulation amplitude, from per-fiber peak field magnitudes computed
% at a reference current (see efield_fiber_max.m).
%
%   pct = vta_segment_pct(fiber_max, amp_mA, ref_mA, threshold_Vmm)
%
%   fiber_max     - [nSeg x 100] per-fiber peak field magnitude at ref_mA
%                   (output of efield_fiber_max.m)
%   amp_mA        - stimulation amplitude(s) to evaluate, e.g. 0.5:0.5:7
%   ref_mA        - reference current the field was solved at (7.0 for
%                   EFields_OSS filenames' "7.0" prefix)
%   threshold_Vmm - VTA field-magnitude threshold (default 0.2 V/mm, the
%                   standard clinical VTA convention)
%
%   Returns pct — [nSeg x numel(amp_mA)], percent of the 100 fibres in each
%   segment whose peak field at that amplitude meets/exceeds threshold_Vmm.
%   Field scales linearly with current (OSS-DBS volume conductor is linear),
%   so field_at_A = fiber_max * (A/ref_mA); equivalently the fixed threshold
%   at ref_mA is threshold_Vmm * ref_mA / A.

if nargin < 4 || isempty(threshold_Vmm)
    threshold_Vmm = 0.2;
end

amp_mA = amp_mA(:)';
nSeg = size(fiber_max, 1);
pct = nan(nSeg, numel(amp_mA));
for a = 1:numel(amp_mA)
    thresh_ref = threshold_Vmm * ref_mA / amp_mA(a);
    pct(:, a) = 100 * mean(fiber_max >= thresh_ref, 2);
end
end
