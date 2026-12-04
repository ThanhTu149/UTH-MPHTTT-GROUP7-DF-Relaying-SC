function data = model_audit(maxSymbols)
% Compare the paper approximation and the common-symbol model against MC.
% Use fixed-size independent one-symbol frames, controlled by explicit seeds.
lambda = [1 2 2 2 3 3 3];
snr = [5 10 15 20];
families = ["PAM","QAM"];
orders = [4 16];
nSymbols = min(maxSymbols,5000000);
blocks = cell(1,numel(families));
for i = 1:numel(families)
    modem = constellation(families(i),orders(i));
    paper = rayleigh_df_ber(modem,snr,lambda,"SC","cdf","paper").';
    symbol = rayleigh_df_ber(modem,snr,lambda,"SC","cdf","symbol").';
    seeds = (6388392+100*i+(1:numel(snr))).';
    measured = NaN(numel(snr),1);
    standardError = measured;
    errors = zeros(numel(snr),1);
    bits = errors;
    for j = 1:numel(snr)
        % A threshold above all possible errors disables adaptive stopping.
        result = rayleigh_df_mc(modem,snr(j),lambda,"SC",seed=seeds(j), ...
            maxSymbols=nSymbols,minErrors=nSymbols*modem.bits+1);
        measured(j) = result.ber;
        standardError(j) = result.standardError;
        errors(j) = result.errors;
        bits(j) = result.bits;
    end
    blocks{i} = table(snr.',repmat(families(i),numel(snr),1), ...
        repmat(orders(i),numel(snr),1),paper,symbol,measured,standardError,errors,bits,seeds, ...
        VariableNames=["snrDb","family","order","berPaper","berSymbol","berMc","berMcSe","bitErrors","bits","seed"]);
end
data = vertcat(blocks{:});
end
