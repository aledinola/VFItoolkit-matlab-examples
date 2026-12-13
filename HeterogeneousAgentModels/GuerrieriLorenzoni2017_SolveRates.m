function rates = GuerrieriLorenzoni2017_SolveRates(market,initialGuess,tolerance,tighteningQuarters)
% Solve for the quarterly interest rates with the toolkit's Type II Anderson method.
% Each response matrix includes the effect of every rate perturbation on all markets.
terminalRate = initialGuess(end);
bestRates = initialGuess(1:end-1);
bestResidual = market(initialGuess);
n = numel(bestRates);
options = struct('type','II','safeguard',1,'memory',3,'regularization',1e-3, ...
    'warmup',2,'maxiter',16,'verbose',0);

for pass=1:8
    largest = norm(bestResidual,Inf);
    if largest<tolerance
        break
    end
    % First adjust the broad shape of the path and the dates of the tightening.
    % Subsequent corrections concentrate on dates near markets that still fail.
    if pass==1
        knots = unique([1:min(tighteningQuarters+2,n),round(linspace(1,n,min(18,n)))]);
        directions = interp1(knots,eye(numel(knots)),(1:n)','linear');
        step = 5e-4;
    else
        outside = find(abs(bestResidual)>=tolerance);
        dates = unique(min(n,max(1,outside+(-2:2))));
        directions = eye(n);
        directions = directions(:,dates);
        step = 1e-4;
    end

    fprintf('Rate update %d: max excess demand %.6g, measuring %d rate responses.\n', ...
        pass,largest,size(directions,2));
    responses = zeros(n,size(directions,2));
    for k=1:size(directions,2)
        up = bestRates+step*directions(:,k);
        upperDemand = market([up;terminalRate]);
        if pass>1 && size(directions,2)<=30
            down = bestRates-step*directions(:,k);
            responses(:,k) = (upperDemand-market([down;terminalRate]))/(2*step);
        else
            responses(:,k) = (upperDemand-bestResidual)/step;
        end
    end
    % Regularized least squares dampens corrections in weakly identified directions.
    [U,S,V] = svd(responses,'econ');
    slopes = diag(S);
    ridge = max(0.15*median(slopes),1e-6);
    correction = directions*V*diag(slopes./(slopes.^2+ridge^2))*U';
    update = @(r,excess) r-0.75*correction*excess;
    % Refresh the linear approximation after a large reduction in excess demand.
    passTarget = max(tolerance,0.03*largest);
    AndersonAcceleration(@evaluate,update,@(e) norm(e,Inf),bestRates,passTarget,options);
end

rates = [bestRates;terminalRate];
assert(norm(bestResidual,Inf)<tolerance,'Transition stalled with maximum excess demand %.8g.',norm(bestResidual,Inf));

    function excess = evaluate(r)
        excess = market([r;terminalRate]);
        if norm(excess,Inf)<norm(bestResidual,Inf)
            bestRates = r;
            bestResidual = excess;
        end
    end
end
