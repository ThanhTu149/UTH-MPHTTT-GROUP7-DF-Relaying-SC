function cases = experiment_scenarios()
% Settings in Bao and Kong (2009), Section IV and the figure captions.
cases = struct('figure',{},'family',{},'order',{},'lambda',{},'combiner',{},'label',{},'style',{});

for order = [4 8 16]
    for n = [0 3 6]
        add(2, "PAM", order, standard(n), "SC", case_label("PAM",order,n), style_by_n(n,[0 3 6]));
    end
end
for order = [4 16 64]
    for n = [0 2 4]
        add(3, "QAM", order, standard(n), "SC", case_label("QAM",order,n), style_by_n(n,[0 2 4]));
    end
end
for order = [4 16 64]
    for n = [3 4 5]
        add(4, "PSK", order, standard(n), "SC", case_label("PSK",order,n), style_by_n(n,[3 4 5]));
    end
end
for family = ["PAM","QAM","PSK"]
    for order = [4 16 64]
        if family == "PSK" && order == 4
            continue
        end
        label = sprintf('%d-%s',order,family);
        if family == "QAM" && order == 4
            label = '4-QAM / QPSK';
        end
        add(5, family, order, standard(4), "SC", label, style_by_n(order,[4 16 64]));
    end
end
for family = ["PAM","QAM","PSK"]
    order = 16;
    add(6, family, order, [1 1.5 0.7 0.8 0.5 1.3 1.2], "SC", "16-"+family+" i.n.d.", "-");
    add(6, family, order, 5*ones(1,7), "SC", "16-"+family+" i.i.d.", "--");
end
seed = RandStream('mt19937ar','Seed',6388392);
sample = rand(seed,1,9);
for family = ["PAM","QAM","PSK"]
    add(7, family, 16, sample, "MRC", "16-"+family+" MRC", "-");
    add(7, family, 16, sample, "SC", "16-"+family+" SC", ":");
end

    function add(fig,family,order,lambda,combiner,label,style)
        entry = struct('figure',fig,'family',family,'order',order,'lambda',lambda, ...
            'combiner',combiner,'label',string(label),'style',string(style));
        cases(end+1) = entry;
    end
end

function lambda = standard(n)
lambda = [1 2*ones(1,n) 3*ones(1,n)];
end

function label = case_label(family,order,n)
label = sprintf('%d-%s, N=%d',order,family,n);
if family == "PSK" && order == 4
    label = sprintf('QPSK, N=%d',n);
end
end

function style = style_by_n(n,levels)
styles = ["-","--",":"];
style = styles(n == levels);
end
