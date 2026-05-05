function [avAct,ciAct,actCST] = getActAtAmplitude(wPAM,data,cond,kamp)

ind = find((data.Amplitude == (floor(kamp/0.5)*0.5)) & (data.cond == cond));

actCST = nan(height(ind),10);

interpfact = mod(kamp, 0.5) / 0.5;

for i = 1:10
    actCST(:,i) = wPAM(ind,i) + interpfact*(wPAM(ind+1,i)-wPAM(ind,i));
end

avAct = mean(actCST);
se = std(actCST)./ sqrt(length(actCST));
ciAct = avAct' + repmat(tinv([0.025 0.975], length(actCST)-1),size(actCST,2),1) .* se';

end