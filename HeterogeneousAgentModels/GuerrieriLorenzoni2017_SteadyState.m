function best = GuerrieriLorenzoni2017_SteadyState(model,params,tolerance)
% Bisect the stationary excess demand for bonds. Return the best evaluated equilibrium.
timer = tic;
low = -0.005;
high = 0.015;
left = evaluate(low);
right = evaluate(high);
assert(left.excessDemand<=0 && right.excessDemand>=0,'Stationary rates do not bracket market clearing.');
best = left;
if abs(right.excessDemand)<abs(best.excessDemand)
    best = right;
end
while high-low>1e-13 && abs(best.excessDemand)>=tolerance/10
    rate = (low+high)/2;
    equilibrium = evaluate(rate);
    if abs(equilibrium.excessDemand)<abs(best.excessDemand)
        best = equilibrium;
    end
    if equilibrium.excessDemand>0
        high = rate;
    else
        low = rate;
    end
end
assert(abs(best.excessDemand)<tolerance,'Stationary excess demand %.8g exceeds tolerance.',best.excessDemand);
best.seconds = toc(timer);

    function eq = evaluate(rate)
        params.r = rate;
        na = numel(model.assets);
        nz = numel(model.income);
        [eq.value,eq.policy] = ValueFnIter_InfHorz(0,na,nz,[],model.assets,model.income, ...
            model.pi,model.returnFn,params,{'beta'},[],model.vf);
        eq.distribution = StationaryDist_InfHorz(eq.policy,0,na,nz,model.pi,model.sim);
        eq.rate = rate;
        eq.excessDemand = gather(sum(eq.distribution.*model.assets,'all'))-params.B;
        assert(isfinite(eq.excessDemand),'Nonfinite stationary bond demand.');
    end
end
