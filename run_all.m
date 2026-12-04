function run_all(profile, selectedFigures)
% Reproduce Figs. 2-7, Extensions 1-4, Bao-Kong errata audit, and diagnostics.
arguments
    profile (1,1) string {mustBeMember(profile,["standard","quick","full","plot"])} = "standard"
    selectedFigures (1,:) double {mustBeMember(selectedFigures,2:11)} = 2:11
end
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'matlab'));
dataDir = fullfile(root,'results','data');
figureDir = fullfile(root,'results','figures');
if ~isfolder(dataDir), mkdir(dataDir); end
if ~isfolder(figureDir), mkdir(figureDir); end
switch profile
    case "quick"
        theorySnr = 0:5:40;
        mcSnr = 0:10:30;
        maxSymbols = 150000;
    case "full"
        theorySnr = 0:40;
        mcSnr = 0:5:40;
        maxSymbols = 30000000;
    otherwise
        theorySnr = 0:40;
        mcSnr = 0:5:40;
        maxSymbols = 2000000;
end

cases = experiment_scenarios();
for number = selectedFigures
    if number == 11
        if profile ~= "plot"
            relay_placement(true);
        end
        fprintf('Finished ext4 (relay placement).\n');
        continue
    end
    prefix = "fig" + number;
    if number == 8, prefix = "ext1"; end
    if number == 9, prefix = "ext2"; end
    if number == 10, prefix = "audit"; end
    dataFile = fullfile(dataDir,prefix+".csv");
    if profile == "plot"
        observations = readtable(dataFile,TextType="string");
    elseif number <= 7
        series = cases([cases.figure] == number);
        observations = evaluate_series(series,theorySnr,mcSnr,maxSymbols,profile);
        writetable(observations,dataFile);
        if number == 7
            writematrix(series(1).lambda,fullfile(dataDir,'fig7_lambda.csv'));
        end
    elseif number == 8
        observations = optimal_relays();
        writetable(observations,dataFile);
    elseif number == 9
        observations = frame_comparison(maxSymbols,profile);
        writetable(observations,dataFile);
    else
        observations = model_audit(maxSymbols);
        writetable(observations,dataFile);
    end
    export_results_figure(number,observations,fullfile(figureDir,prefix));
    fprintf('Finished %s (%d rows).\n',prefix,height(observations));
end
if profile ~= "plot"
    paper_formulas_audit(true);
    reproduction_diagnostics();
end
end

function data = evaluate_series(cases,theorySnr,mcSnr,maxSymbols,profile)
chunks = cell(size(cases));
for i = 1:numel(cases)
    setup = cases(i);
    modem = constellation(setup.family,setup.order);
    theory = rayleigh_df_ber(modem,theorySnr,setup.lambda,setup.combiner).';
    n = (numel(setup.lambda)-1)/2;
    seed = (10000*setup.figure + 100*i + (1:numel(theorySnr))).';
    status = repmat("not_requested",numel(theorySnr),1);
    data = series_table(theorySnr,setup.label,setup.family,setup.order,n, ...
        setup.combiner,setup.style,ones(numel(theorySnr),1),theory,seed,status,profile);
    for k = find(ismember(theorySnr,mcSnr))
        if theory(k)*maxSymbols*modem.bits < 10
            data.mcStatus(k) = "skipped_rare";
            continue
        end
        sample = rayleigh_df_mc(modem,theorySnr(k),setup.lambda,setup.combiner, ...
            seed=seed(k),maxSymbols=maxSymbols);
        data(k,:) = fill_sample(data(k,:),sample);
    end
    chunks{i} = data;
end
data = vertcat(chunks{:});
end

function data = optimal_relays()
families = ["PAM","PAM","PAM","QAM","QAM","PSK","PSK"];
orders = [4 8 16 4 16 4 16];
snrValues = 5:5:30;
chunks = cell(1,numel(families)*9);
for i = 1:numel(families)
    modem = constellation(families(i),orders(i));
    label = sprintf('%d-%s',orders(i),families(i));
    for n = 0:8
        lambda = [1 2*ones(1,n) 3*ones(1,n)];
        ber = rayleigh_df_ber(modem,snrValues,lambda,"SC").';
        data = series_table(snrValues,label,families(i),orders(i),n,"SC","-", ...
            ones(numel(ber),1),ber,NaN(numel(ber),1),repmat("not_requested",numel(ber),1),"theory");
        chunks{(i-1)*9+n+1} = data;
    end
end
data = vertcat(chunks{:});
end

function data = frame_comparison(maxSymbols,profile)
theorySnr = 0:1:30;
mcSnr = 0:5:30;
lambda = [1 2 2 2 3 3 3];
chunks = cell(1,6);
next = 0;
for family = ["QAM","PSK"]
    modem = constellation(family,16);
    for frame = [1 10 100]
        next = next+1;
        label = "16-"+family+", L="+frame;
        seed = (90000+100*next+(1:numel(theorySnr))).';
        if frame == 1
            theory = rayleigh_df_ber(modem,theorySnr,lambda,"SC","cdf","symbol",1).';
        else
            theory = rayleigh_df_ber(modem,theorySnr,lambda,"SC","cdf","paper",frame).';
        end
        styles = ["-","--",":"];
        style = styles([1 10 100] == frame);
        data = series_table(theorySnr,label,family,16,3,"SC",style, ...
            repmat(frame,numel(seed),1),theory,seed,repmat("not_requested",numel(seed),1),profile);
        for k = find(ismember(theorySnr,mcSnr))
            sample = rayleigh_df_mc(modem,theorySnr(k),lambda,"SC", ...
                frame=frame,seed=seed(k),maxSymbols=maxSymbols);
            data(k,:) = fill_sample(data(k,:),sample);
        end
        chunks{next} = data;
    end
end
data = vertcat(chunks{:});
end

function data = series_table(snr,label,family,order,n,combiner,style,frame,theory,seed,status,profile)
count = numel(snr);
data = table(snr.',repmat(string(label),count,1),repmat(string(family),count,1), ...
    repmat(order,count,1),repmat(n,count,1),repmat(string(combiner),count,1), ...
    repmat(string(style),count,1),frame,theory,NaN(count,1),NaN(count,1),zeros(count,1), ...
    zeros(count,1),zeros(count,1),seed,status,repmat(profile,count,1), ...
    VariableNames=["snrDb","series","family","order","nRelays","combiner","style", ...
    "frameLength","berTheory","berMc","berMcSe","bitErrors","bits","frames","seed","mcStatus","profile"]);
end

function row = fill_sample(row,sample)
row.berMc = sample.ber;
row.berMcSe = sample.standardError;
row.bitErrors = sample.errors;
row.bits = sample.bits;
row.frames = sample.frames;
row.mcStatus = "measured";
if sample.errors == 0
    row.mcStatus = "zero_errors";
elseif sample.errors < 200
    row.mcStatus = "below_error_target";
end
end
