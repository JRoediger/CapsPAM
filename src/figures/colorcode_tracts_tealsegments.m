function colorcode_tracts_tealsegments(im)

Patches = findobj(get(im, 'Children'), 'flat', 'Type', 'Patch');

% 2) Build a teal colormap with 10 distinct colors (dark -> light teal),
%    kept slightly desaturated to coexist with the warm effect colormap.
fiber10 = [ ...
    0.15 0.35 0.40
    0.20 0.40 0.45
    0.25 0.45 0.50
    0.30 0.50 0.55
    0.35 0.55 0.60
    0.40 0.60 0.65
    0.50 0.65 0.70
    0.60 0.70 0.75
    0.70 0.75 0.80
    0.80 0.80 0.85 ];

% fiber10 = [ ...
%     0.10 0.42 0.48   % 1  deep petrol
%     0.12 0.50 0.55   % 2
%     0.14 0.58 0.62   % 3
%     0.16 0.66 0.68   % 4
%     0.18 0.72 0.72   % 5  cyan-teal
%     0.22 0.75 0.66   % 6
%     0.30 0.78 0.58   % 7
%     0.40 0.80 0.52   % 8
%     0.52 0.82 0.50   % 9
%     0.64 0.84 0.50]; % 10 yellow-green edge

alpha_vals = linspace(0.35, 0.85, 10);
alpha_vals = linspace(0.6, 0.6, 10);




for k = 1:10
    for hemi = ["left","right"]
        name = sprintf('CSTd_%d_%s', k, hemi);

        p = findobj(Patches, 'DisplayName', name);
        if isempty(p)
            warning('Patch not found: %s', name);
            continue
        end

        edgecol = fiber10(k,:) * 0.95;

        set(p, ...
            'FaceColor', fiber10(k,:), ...
            'EdgeColor', 'none', ...
            'EdgeColor', edgecol, 'LineWidth', 0.1, ...
            'FaceAlpha', 0.5, ...   % alpha needed for depth effect
            'FaceAlpha', alpha_vals(k), ...   % alpha needed for depth effect
            'SpecularStrength', 0.25, ...
            'DiffuseStrength', 0.9, ...
            'AmbientStrength', 0.35,...,
            'SpecularExponent', 15);
    end
end