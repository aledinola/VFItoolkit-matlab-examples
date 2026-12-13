clear,clc,close all

% Guerrieri and Lorenzoni (2017): flexible-price equilibrium after a credit tightening.
% Run this script with the VFI Toolkit on the MATLAB path and a supported GPU.

%% 1. Calibration and grids (one period is a quarter)
Params = struct();
Params.beta = 0.9774;
Params.gamma = 4;                % Relative risk aversion
Params.eta = 1.5;                % Curvature of utility from leisure
Params.psi = 15.8819;            % Weight on leisure
Params.omega = 0;                % Flexible prices
Params.v = 0.1670;               % Unemployment benefit
Params.B = 2.6712;               % Supply of government bonds
Params.Bprime = Params.B;
Params.nhours = 301;             % Equally spaced choices from zero to one
jobLoss = 0.0573;
jobFinding = 0.882;
persistence = 0.967;
innovationVariance = 0.017;
tauchenWidth = 2.1;
incomeStates = 13;               % Includes unemployment
initialLimit = 1.6005;
finalLimit = 0.8767;
tighteningQuarters = 6;
T = 150;
baseAssetPoints = 101;
interiorBondPoints = 255;
tolerance = 1e-4;                % Absolute excess demand in bond units

% Quarter 1 is the first tightening. Quarter T has the final stationary rate.
limits = linspace(initialLimit, finalLimit, tighteningQuarters+1);
ParamPath = struct('phi',[limits(2:end), repmat(finalLimit,1,T-tighteningQuarters)]);
lowerBond = -1.25*initialLimit;
upperBond = 20;
assets = lowerBond+(upperBond-lowerBond)*expm1(linspace(0,1,baseAssetPoints)')/expm1(1);
model = struct();
model.assets = unique([assets; -limits(:)]);
[model.income,model.pi] = incomeProcess(incomeStates,jobLoss,jobFinding, ...
    persistence,innovationVariance,tauchenWidth);
% Labor is optimized inside the return conditional on next-period bonds.
model.returnFn = @(aprime,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega,nhours) ...
    GuerrieriLorenzoni2017_IndirectReturn(aprime,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega,nhours);
model.vf = struct('gridinterplayer',1,'ngridinterp',interiorBondPoints,'verbose_advice',0);
model.sim = struct('gridinterplayer',1,'ngridinterp',interiorBondPoints,'tolerance',1e-12);
model.pathVF = model.vf;
model.pathVF.divideandconquer = 1;
model.pathVF.localsearch = 0;

%% 2. Initial steady state
Params.phi = initialLimit;
initial = GuerrieriLorenzoni2017_SteadyState(model,Params,tolerance);

%% 3. Final steady state
Params.phi = finalLimit;
terminal = GuerrieriLorenzoni2017_SteadyState(model,Params,tolerance);
steadyStates = table(["Initial";"Final"],[initial.rate;terminal.rate], ...
    [initial.excessDemand;terminal.excessDemand],[initial.seconds;terminal.seconds], ...
    'VariableNames',{'SteadyState','QuarterlyRate','ExcessBondDemand','Seconds'});
disp(steadyStates)

%% 4. Equilibrium transition
% Start from a linear interpolation of the two stationary interest rates.
% Anderson uses measured responses of bond demand to changes in quarterly rates.
rateGuess = linspace(initial.rate,terminal.rate,T)';
market = @(rates) GuerrieriLorenzoni2017_BondMarket(model,Params,ParamPath,initial,terminal,rates);
timer = tic;
quarterlyRate = GuerrieriLorenzoni2017_SolveRates(market,rateGuess,tolerance,tighteningQuarters);
transitionSeconds = toc(timer);

%% 5. Check market clearing at the returned prices
[excessDemand,checks] = GuerrieriLorenzoni2017_BondMarket(model,Params,ParamPath,initial,terminal,quarterlyRate);
[maximumResidual,worstQuarter] = max(abs(excessDemand));
assert(maximumResidual<tolerance,'The returned rate path fails the market-clearing tolerance.');
assert(checks.aggregateDifference<1e-10 && checks.carryDifference<1e-10 && checks.massError<1e-10, ...
    'Bond aggregation or distribution accounting failed the independent check.');
transition = table((1:T)',quarterlyRate,[excessDemand;NaN], ...
    'VariableNames',{'Quarter','QuarterlyRate','ExcessBondDemand'});
fprintf('Transition solve %.2f s. Largest absolute excess demand %.10g (quarter %d, signed %+.10g).\n', ...
    transitionSeconds,maximumResidual,worstQuarter,excessDemand(worstQuarter));
fprintf('Largest difference between chosen and carried bonds %.3g.\n',checks.carryDifference);
figure('Name','Guerrieri and Lorenzoni (2017)');
plot(0:T,100*[initial.rate;quarterlyRate],'LineWidth',1.5)
xlabel('Quarter'); ylabel('Quarterly interest rate (%)'); grid on

function [z,P] = incomeProcess(n,jobLoss,jobFinding,rho,variance,width)
% Employed workers follow a Tauchen chain. New hires draw from its invariant law.
[logZ,employed] = discretizeAR1_Tauchen(0,rho,sqrt(variance),n-1,width);
employed = employed./sum(employed,2);
hire = invariantDistribution(employed);
P = [1-jobFinding, jobFinding*hire'; jobLoss*ones(n-1,1), (1-jobLoss)*employed];
z = [0;exp(logZ)];
z = z/(z'*invariantDistribution(P));
end

function mass = invariantDistribution(P)
n = size(P,1);
system = eye(n)-P';
system(end,:) = 1;
mass = system\[zeros(n-1,1);1];
end
