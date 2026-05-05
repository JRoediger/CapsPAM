function R2 = getCoD(yHat,y)

% remove nans
nanind = isnan(y)|isnan(yHat);
y(nanind) = [];
yHat(nanind) = [];

% Sum of squared residuals
SSR = sum((yHat - y).^2);
% Total sum of squares
TSS = sum(((y - mean(y)).^2));
% R squared
R2 = 1 - SSR/TSS;