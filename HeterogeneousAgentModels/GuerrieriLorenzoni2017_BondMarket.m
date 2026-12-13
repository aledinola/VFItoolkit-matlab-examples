function [excessDemand,checks] = GuerrieriLorenzoni2017_BondMarket(model,params,paramPath,initial,terminal,rates)
% Solve households backward and propagate their distribution forward at given rates.
T = numel(rates);
na = numel(model.assets);
nz = numel(model.income);
pricePath.r = rates(:)';
params.r = terminal.rate;
options.verbose = 0;
[~,policy] = ValueFnOnTransPath_InfHorz(pricePath,paramPath,T,terminal.value,terminal.policy, ...
    params,0,na,nz,[],model.assets,model.income,model.pi,{'beta'},model.returnFn,options,model.pathVF);
distribution = AgentDistOnTransPath_InfHorz(initial.distribution,pricePath,paramPath,policy, ...
    0,na,nz,model.pi,T,params,options,model.sim);

% A fine-grid choice is stored as a coarse interval and an index within it.
lower = reshape(gather(policy(1,:,:,1:T-1)),na,nz,T-1);
weight = (reshape(gather(policy(2,:,:,1:T-1)),na,nz,T-1)-1)/(model.vf.ngridinterp+1);
choices = model.assets(lower)+weight.*(model.assets(min(lower+1,na))-model.assets(lower));
mass = gather(distribution);
demand = reshape(sum(choices.*mass(:,:,1:T-1),[1 2]),[],1);
excessDemand = demand-params.Bprime;
assert(all(isfinite(excessDemand)),'Nonfinite bond demand on the transition.');

if nargout>1
    f.Bonds = @(aprime,a,z) aprime;
    aggregates = EvalFnOnTransPath_AggVars_InfHorz(f,distribution,policy,pricePath,paramPath, ...
        params,T,0,na,nz,[],model.assets,model.income,options,model.sim);
    publicDemand = gather(aggregates.Bonds.Mean);
    carried = reshape(sum(mass(:,:,2:T).*model.assets,[1 2]),[],1);
    checks.aggregateDifference = max(abs(demand-reshape(publicDemand(1:T-1),[],1)));
    checks.carryDifference = max(abs(demand-carried));
    checks.massError = max(abs(sum(mass,[1 2])-1),[],'all');
end
end
