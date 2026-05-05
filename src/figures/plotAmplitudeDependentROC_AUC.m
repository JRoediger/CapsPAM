function rocTable = plotAmplitudeDependentROC_AUC(data, minN, col, amps)
% plotAmplitudeDependentROC_AUC
% Plots overall and amplitude-specific ROC curves and returns AUC table.

    if nargin < 2 || isempty(minN)
        minN = 10;
    end

    % ---- extract + clean ----
    A = data.Amplitude;
    y = data.ClinAny;
    p = data.yhat;
    valid = ~isnan(A) & ~isnan(y) & ~isnan(p);
    A = A(valid);  y = y(valid);  p = p(valid);
    y = double(y > 0.5);

    % ---- group by amplitude ----
    [Au,~,g] = unique(A, 'sorted');
    auc      = nan(size(Au));
    nPer     = zeros(size(Au));
    nPos     = zeros(size(Au));
    nNeg     = zeros(size(Au));
    didPlot  = false(size(Au));

    % ---- figure ----
    figure('Color','w'); hold on; box on;

    % overall ROC (full dataset)
    overallAUC = NaN;
    if numel(unique(y)) == 2
        [Xall, Yall, ~, overallAUC] = perfcurve(y, p, 1);
        plot(Xall, Yall, 'Color', col, 'LineWidth', 2.2);
    end

    % amplitude ROCs (thin lines)
    for i = 1:numel(Au)
        idx = (g == i);
        yi = y(idx);
        pi = p(idx);
        nPer(i) = numel(yi);
        nPos(i) = sum(yi==1);
        nNeg(i) = sum(yi==0);

        if nPer(i) < minN || nPos(i) == 0 || nNeg(i) == 0 || ~any(Au(i)==amps)
            continue;
        end

        [X, Y, ~, auc(i)] = perfcurve(yi, pi, 1);
        plot(X, Y, '-', 'Color', col, 'LineWidth', 0.3);
        didPlot(i) = true;
    end

    % diagonal chance line
    plot([0 1], [0 1], '--', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.8);
    axis([0 1 0 1]);
    axis square;
    set(gca, 'XTick', 0:0.2:1, 'YTick', 0:0.2:1);
    xlabel('1 − Specificity');
    ylabel('Sensitivity');
    grid off;

    % legend
    leg = strings(0,1);
    if ~isnan(overallAUC)
        leg(end+1) = sprintf('Overall (AUC=%.2f)', overallAUC);
    end
    idxShow = find(didPlot);
    for k = 1:numel(idxShow)
        i = idxShow(k);
        leg(end+1) = sprintf('%.1f mA (AUC=%.2f)', Au(i), auc(i));
    end
    if ~isempty(leg)
        legend(leg, 'Location','southeast');
    end

    % ---- output table ----
    rocTable = table(Au, auc, nPer, nPos, nNeg, didPlot, ...
        'VariableNames', {'Amplitude','AUC','N','Npos','Nneg','Plotted'});

    % overall row
    rocTable = [rocTable; ...
        table(NaN, overallAUC, numel(y), sum(y==1), sum(y==0), true, ...
        'VariableNames', {'Amplitude','AUC','N','Npos','Nneg','Plotted'})];
end