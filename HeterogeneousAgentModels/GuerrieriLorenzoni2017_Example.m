% Example based on Guerrieri & Lorenzoni (2017) - Credit Crises, Precautionary Savings, and the Liquidity Trap
% Compute both stationary equilibria and the flexible-price transition with standard shooting.
% Set runAnderson to true to compare Anderson with shooting. The figures use the shooting path.
% For details of the model itself, see the original paper: https://ideas.repec.org/a/oup/qjecon/v132y2017i3p1427-1467..html
%
% Note: The values of the parameters reported in Table 1 GL2017 paper are not the actual parameters. 
% The values in this example are instead taken from their codes. See the replication for full explanation.
%
% Relatedly, the GL2017 code imports an 'income_process.mat'. To avoid this
% dependency I here use Tauchen method with hyperparameter q=2.1 which
% gives almost the exact same grid and transition for the exogenous shock process on z.
% [I believe their income_process.mat was a Tauchen-Hussey discretization,
% which is much the same for 13 points as Tauchen with hyperparameter q=2.1]
%
% The example writes GL2017A.mat in the current directory.
%
% This example is hard-coded to depend on having a GPU.

%% To translate Guerrieri & Lorenzoni (2017) into the standard setup of VFI Toolkit I use following:
% d variables: n_it
% aprime variables: b_{i,t+1}
% a variables: b_it
% z variables: theta_it, e_it

runAnderson=false;

%% Number of grid points
n_d=31; % Endogenous labor
n_a=101; % Assets
n_theta=13;

vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=25; % # points on next period endogenous state, between every two consecutive points in the grid on the endogenous state
simoptions.gridinterplayer=vfoptions.gridinterplayer;
simoptions.ngridinterp=vfoptions.ngridinterp;

%% Parameters
% (mostly from G&L2017, Table 1)
Params.beta=0.9774; %Model period is one-quarter of a year.

Params.gamma=4; % Coefficient of relative risk aversion
Params.eta=1.5; % Curvature of utility from leisure
Params.psi=15.8819; % Coefficient on leisure in utility

Params.pi_eu=0.0573; % Transition to unemployment (the last three comes from their code, not paper)
Params.pi_ue=0.882; % Transition to employment
% Note: you cannot change pi_eu or pi_ue without changing the return
% function because the implied uncondtional probability of being unemployed
% is hard coded there.
Params.rho=0.967; % Persistence of productivity shock (G&L2017 call this rho)
Params.sigmasq_epsilon=0.017; % Variance of the shock to the log-AR(1) process on labour productivity.
Params.tauchenq=2.1; % I have reverse engineered this value from the grid of GL2017 (copy of their grid is included in their codes). They themselves reverse engineered choice of roughly 2.1 so that the variance of the resulting process (variance of 12-state markov logz) is as close as possible to what it should be (variance of true AR(1) logz).
% This choice of tauchenq is crucial to the results/replication of GL2017. It means
% that the min and max productivity shocks in the model, while they have the correct variance, have a range which
% is roughly just +-standard deviation. This raises the equilibrium interest rate.
% (See 'Comment' on blog at vfitoolkit.com: http://www.vfitoolkit.com/updates-blog/2020/transition-paths-example-based-on-guerrieri-lorenzoni-2017/ )

Params.v=0.1670; % Unemployment benefit
Params.B=2.6712; % Bond supply
Params.Bprime=Params.B; % Bond supply is unchanging (for most of the paper); this is needed as it is part of government budget constraint that determines lump-sum tax tau_t. (Obviously B=Bprime must hold in any stationary general eqm.)
% For creating graphs later it will be useful to store both the initial and final values of phi
Params.phi_initial=1.6005;
Params.phi_final=0.8767;
Params.phi=Params.phi_initial; % Borrowing limit

Params.r=0.006; % General equilibrium interest rate (I use this instead of q). This is just an initial guess. [Model is quarterly, so this corresponds to roughly 2.4% (=4*r) at an annual rate. (Ignoring compounding.)]
% Params.tau % Lump-sum taxes, determined in general equilibrium (I implement it directly inside the ReturnFn)

Params.omega=0; % Flexible-price economy

%% Create the grid for exogenous shocks z, and the transition matrix for these (using Tauchen method)

% Create markov process for the exogenous income (based on idea of employment and unemployment states, following Imrohoroglu, 1989).
[theta1_grid,pi_theta1]=discretizeAR1_Tauchen(0,Params.rho,sqrt(Params.sigmasq_epsilon),n_theta-1,Params.tauchenq);
z_grid=[0; exp(theta1_grid)];
% G&L2017, pg 1438 "when first employed, workers draw theta from its unconditional distribution"; so here compute the unconditional distribution
pistar_theta1=ones(n_theta-1,1)/(n_theta-1);
for ii=1:10^4 % There is a more efficient form to do this directly from a formula but I am feeling lazy. %FIX THIS LATER!!!
    pistar_theta1=pi_theta1'*pistar_theta1; 
end

pi_z=[(1-Params.pi_ue), Params.pi_ue*pistar_theta1'; Params.pi_eu*ones(n_theta-1,1),(1-Params.pi_eu)*pi_theta1];
% Rows did not sum to one due to rounding errors at order of 10^(-11), fix this
pi_z=pi_z./sum(pi_z,2);
pistar_z=ones(n_theta,1)/n_theta;
for ii=1:10^4 %  % There is a more efficient way to do this directly from a formula but I am feeling lazy. %FIX THIS LATER!!!
    pistar_z=pi_z'*pistar_z; % Formula could be used to find stationary dist of the employment unemployment process, then just combine with stationary dist of theta1, which is already calculated
end
% "The average level of theta is chosen so that yearly output in the initial steady state is normalized to 1"
z_grid=z_grid/sum(z_grid.*pistar_z);
% Double-check that this is 1
% sum(z_grid.*pistar_z)

% That the "normalized to 1" refers to E[theta] and not E[n*theta] is clear from setting
% v=0.1 to satisfy "For the unemployment benefit, we also follow Shimer
% (2005) and set it to 40% of average labor income." (pg 1438)
% Note, they do not actually ever normalize to 1 in the codes, GL2017 has E[theta]=1.0718


%% Grids
% Set grid for asset holdings
Params.alowerbar=-1.25*Params.phi; % This seems reasonable (No-one can go below -Params.phi in any case). Note that Fischer deflation experiment (second last part of paper) won't work unless this is below -1.1*phi
Params.aupperbar=20; % Not clear exactly what value is appropriate, have gone with this, and checked that increasing it makes no difference.
a_grid=(Params.aupperbar-Params.alowerbar)*(1/(exp(1)-1))*(exp(linspace(0,1,n_a)')-1)+Params.alowerbar;
% GL2017 codes use alowerbar of -2 and aupperbar of 50, but since no-one
% goes anywhere near 50 this seems excessive (even for them 0.9995 of population ends up below 20.8690). 

%Bring model into the notational conventions used by the toolkit
d_grid=linspace(0,1,n_d)'; % Labor supply

n_z=n_theta;

%Create descriptions of SS values as functions of d_grid, a_grid, s_grid &
%pi_s (used to calculate the integral across the SS dist fn of whatever
%functions you define here)
FnsToEvaluate.A = @(d, aprime,a,z) a; % Aggregate assets (which is this periods state)

%Now define the functions for the General Equilibrium conditions
    %Should be written as LHS of general eqm eqn minus RHS, so that 
    %the closer the value given by the function is to zero, the closer 
    %the general eqm condition is to holding.
GeneralEqmEqns.ZeroAggAssets = @(A,B) A-B; %The requirement that the aggregate assets (lending and borrowing; by government and private) equal zero

%% 
DiscountFactorParamNames={'beta'};

ReturnFn=@(d,aprime,a,z, r, gamma, psi, eta, phi, v,B,Bprime,omega) GuerrieriLorenzoni2017_ReturnFn(d,aprime,a,z, r, gamma, psi, eta, phi, v,B,Bprime,omega);


%% Solve the initial stationary equilibrium
% GL2007 refer to this as the initial steady-state equilibrium, which it is not. It is the inital stationary equilibrium. (there are plenty of shocks at the idiosyncratic level, hence not steady-state which means the absence of shocks)
% Comment: The 'steady-state equilibrium' is standard in literature, but I personally consider it misleading and 
% prefer the term 'stationary equilibrium' as being more accurate.
% [Relatedly: there is a difference in a Representative Agent DSGE between the steady-state value and the mean 
% value of the model with shocks! Think carefully about why this is and you will understand my insistence of use 
% of stationary rather than steady-state language.]

%Use the toolkit to find the equilibrium price index
GEPriceParamNames={'r'}; %,'tau'

heteroagentoptions.verbose=1;
disp('Calculating price vector corresponding to the stationary eqm')
wait(gpuDevice);
solveTimer=tic;
[p_eqm_initial,GeneralEqmCondn_initial]=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, 0, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
wait(gpuDevice);
steadySeconds_initial=toc(solveTimer);
fprintf('Steady state initial: %.6f s, quarterly r=%.12g\n',steadySeconds_initial,p_eqm_initial.r);

Params.r=p_eqm_initial.r;
Params_initial=Params; 

%% Now that we know what the equilibrium price is, lets calculate a bunch of other things associated with the equilibrium

disp('Calculating various equilibrium objects')
[V_initial,Policy_initial]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames, [],vfoptions);

% PolicyValues=PolicyInd2Val_InfHorz(Policy,n_d,n_a,n_s,d_grid,a_grid,vfoptions);

StationaryDist_initial=StationaryDist_InfHorz(Policy_initial,n_d,n_a,n_z,pi_z,simoptions);

AggVars_initial=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist_initial, Policy_initial, FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
bondResidual_initial=gather(AggVars_initial.A.Mean-Params.B);
fprintf('Steady state initial: A-B=%.12g\n',bondResidual_initial);

% Some things you might want to take a look at just to see what is going on.
% p_eqm_initial
% AggVars_initial
% [Params.B, Params.Bprime]
% 
% Policy_initial(2,1000:end,11:13)
% plot(shiftdim(Policy_initial(2,:,:),1))
% plot(shiftdim(Policy_initial(2,:,:),1)-(1:1:n_a)'.*ones(n_a,n_z))
% plot(sum(StationaryDist_initial,2))
% plot(cumsum(sum(StationaryDist_initial,2)))


%% Final stationary equilibrium
Params.phi=Params.phi_final;

wait(gpuDevice);
solveTimer=tic;
[p_eqm_final,GeneralEqmCondn_final]=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, 0, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
wait(gpuDevice);
steadySeconds_final=toc(solveTimer);
fprintf('Steady state final: %.6f s, quarterly r=%.12g\n',steadySeconds_final,p_eqm_final.r);

Params.r=p_eqm_final.r;
Params_final=Params;

[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames, [], vfoptions);

% PolicyValues=PolicyInd2Val_InfHorz(Policy,n_d,n_a,n_s,d_grid,a_grid,vfoptions);

StationaryDist_final=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_z,pi_z,simoptions);

AggVars_final=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist_final, Policy_final, FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
bondResidual_final=gather(AggVars_final.A.Mean-Params.B);
fprintf('Steady state final: A-B=%.12g\n',bondResidual_final);

%% Compute Annual GDP

% GL2017 describe Figure 1 as "Figure I shows the optimal values of consumption and labor supply as a function of the initial level of bond
% holdings". This is incorrect. The x-axis is not the level of bond holdings, it is bond-holdings as a fraction of annual output. I follow GL2017 in what
% they plot, adding the footnote to bottom of figure to explain what is actually graphed.
% In fact this is true of many of the Figures of GL2017, which label the x-axis as either b or B, but are in fact reporting b (or B) divided by
% annual output. To do this I need to compute annual GDP: quarterly output is y=theta*n. Following few lines do this (together with multiplication by 4 to make it annual)
FnsToEvaluateExtra.Output = @(d, aprime,a,z) d*z; % Output

QuarterlyOutput_initial=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist_initial, Policy_initial, FnsToEvaluateExtra,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
QuarterlyOutput_final=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist_final, Policy_final, FnsToEvaluateExtra,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);

AnnualOutput_initial=4*QuarterlyOutput_initial.Output.Mean;
AnnualOutput_final=4*QuarterlyOutput_final.Output.Mean;

%% Figure 1

% We want to plot consumption, first set up a function that returns the value of consumption
Fig1FnsToEvaluate.Consumption = @(d, aprime,a,z,r, v, B, Bprime) GuerrieriLorenzoni2017_ConsumptionFn(d, aprime, a, z,r, v, B, Bprime); % Consumption
% Now evaluate it on the grid
ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_InfHorz(Policy_initial, Fig1FnsToEvaluate, Params_initial, [], n_d, n_a, n_z, d_grid, a_grid, z_grid,simoptions);

figure(1)
subplot(2,1,1); plot(a_grid,ValuesOnGrid.Consumption(:,2),a_grid,ValuesOnGrid.Consumption(:,8))
% legend('Mean','10th','25th','Median')
title({'Consumption'})
xlabel('Bond holdings')
% Labour supply is the d variable
subplot(2,1,2); plot(a_grid,d_grid(Policy_initial(1,:,2)),a_grid,d_grid(Policy_initial(1,:,8)))
legend('\theta^2','\theta^8');
title({'Labor Supply'})
xlabel('Bond holdings')
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure1.pdf'])

% Now a version that reproduces GL2017 exactly
subplot(2,1,1); plot(a_grid/AnnualOutput_initial,ValuesOnGrid.Consumption(:,2),a_grid/AnnualOutput_initial,ValuesOnGrid.Consumption(:,8))
% legend('Mean','10th','25th','Median')
title({'Consumption'})
xlabel('Bond holdings as fraction of annual output')
ylabel('(Quarterly)')
% Labour supply is the d variable
subplot(2,1,2); plot(a_grid/AnnualOutput_initial,d_grid(Policy_initial(1,:,2)),a_grid/AnnualOutput_initial,d_grid(Policy_initial(1,:,8)))
legend('\theta^2','\theta^8');
title({'Labor Supply'})
xlabel('Bond holdings as fraction of annual output')
ylabel('(Quarterly)')
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure1_GL2017.pdf'])

%% Figure 4
figure(4)
% Unclear from GL2017 paper what is plotted in the top panel.
% From their codes it is clear that it is 'mean based on the unconditional
% distribution of the exogenous shock' (note that this is not the same
% as the 'mean based on the distribution of agents at that asset level').
subplot(2,1,1); plot(a_grid,sum(a_grid(shiftdim(Policy_initial(2,:,:),1)).*pistar_z',2)-a_grid,a_grid,sum(a_grid(shiftdim(Policy_final(2,:,:),1)).*pistar_z',2)-a_grid)
subplot(2,1,2); plot(a_grid,sum(StationaryDist_initial,2), a_grid,sum(StationaryDist_final,2))
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure4.pdf'])

% Now a version that reproduces GL2017 exactly
% Note: they are reporting x-axes that are 'as a fraction of initial annual
% output' for the final equilibrium results, not the final annual output.
% (Although in practice initial and final annual output are almost equal)
% For the top panel in fact everything (both axes) is as a fraction of
% initial annual output.
subplot(2,1,1); plot(a_grid/AnnualOutput_initial,(sum(a_grid(shiftdim(Policy_initial(2,:,:),1)).*pistar_z',2)-a_grid)/AnnualOutput_initial,a_grid/AnnualOutput_initial,(sum(a_grid(shiftdim(Policy_final(2,:,:),1)).*pistar_z',2)-a_grid)/AnnualOutput_initial)
title('bond accumulation policy')
subplot(2,1,2); plot(a_grid/AnnualOutput_initial,sum(StationaryDist_initial,2), a_grid/AnnualOutput_initial,sum(StationaryDist_final,2))
title('bond distribution')
legend('Initial Steady State','Final Steady State');
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure4_GL2017.pdf'])

%% Compute the transition path
% For this we need the following extra objects: PricePathOld, PriceParamNames, ParamPath, ParamPathNames, T, V_final, StationaryDist_init
% (already calculated V_final & StationaryDist_init above)

% Number of time periods to allow for the transition (if you set T too low
% it will cause problems, too high just means run-time will be longer).
T=150

% We want to look at a one off unanticipated path of phi. ParamPath & PathParamNames are thus given by
ParamPath.phi=Params.phi_final*ones(1,T); % ParamPath is matrix of size 'number of parameters that change over path'-by-T
temp=linspace(Params.phi_initial,Params.phi_final,7); ParamPath.phi(1:6)=temp(2:7); % At t=0, is inital stationary distribution, then falls over the following 6 periods to equal 0.525, remains there
% (the way ParamPath is set is designed to allow for a series of changes in the parameters)

% We need to give an initial guess for the price path on interest rates
PricePath0.r=[linspace(-0.01, p_eqm_final.r, floor(T/3)), p_eqm_final.r*ones(1,T-floor(T/3))]; % For each price/parameter that will be determined in general eqm over transition path PricePath0 is matrix of size 1-by-T

% Rewrite the aggregate variable to be next period bonds rather than
% current bonds as this is the actual timing of the decision which the
% interest rate (r) effects
FnsToEvaluate.Aprime = @(d, aprime,a,z) aprime; % Aggregate assets decisions

% General equilibrium conditions (for the transition path)
TransPathGeneralEqmEqns.ZeroNetAssets = @(Aprime,Bprime) Aprime-Bprime;
% Note: For this model the transition path has the same general equilibrium conditions as the stationary equilibrium, but this will not always be true for more complex models.

transpathoptions.GEnewprice=3;
% Need to explain to transpathoptions how to use the GeneralEqmEqns to
% update the general eqm transition prices (in PricePath).
transpathoptions.GEnewprice3.howtoupdate=... % a row is: GEcondn, price, add, factor
    {'ZeroNetAssets','r',0,0.0001}; % ZeroNetAssets GE condition will be positive if r is too big, so subtract
% Note: the update is essentially new_price=price+factor*add*GEcondn_value-factor*(1-add)*GEcondn_value
% Notice that this adds factor*GEcondn_value when add=1 and subtracts it what add=0
% A small 'factor' will make the convergence to solution take longer, but too large a value will make it 
% unstable (fail to converge). Technically this is the damping factor in a shooting algorithm.

% NOTE TO SELF: 0.01 seems too big, 0.0001 may be too small. Might be better with 0.001

% Now just run the TransitionPath_InfHorz command (all of the other inputs
% are things we had already had to define to be able to solve for the
% initial and final equilibria)
transpathoptions.weightscheme=1;
transpathoptions.verbose=1;

% For transition paths we want to use divide-and-conquer, so create an alternative version of vfoptions for these
vfoptionspath=vfoptions;
vfoptionspath.divideandconquer=1;

transpathoptions.toleranceGEcondns=1e-4;

%% Optional flexible-price transition with Anderson acceleration
if runAnderson
    andersonOptions=transpathoptions;
    andersonOptions.GEnewprice=2;
    andersonOptions.GEnewprice2.howtoupdate=transpathoptions.GEnewprice3.howtoupdate;

    wait(gpuDevice);
    solveTimer=tic;
    [PricePath_Anderson,GeneralEqmCondnPath_Anderson]=TransitionPath_InfHorz(PricePath0, ParamPath, T, V_final, StationaryDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, TransPathGeneralEqmEqns, Params, DiscountFactorParamNames, andersonOptions, simoptions, vfoptionspath);
    wait(gpuDevice);
    andersonSeconds=toc(solveTimer);
    andersonResidual=gather(max(abs(GeneralEqmCondnPath_Anderson.ZeroNetAssets)));
    fprintf('Anderson: %.6f s, max bond residual=%.12g\n',andersonSeconds,andersonResidual);
end

%% Flexible-price transition with standard shooting
wait(gpuDevice);
solveTimer=tic;
[PricePath,GeneralEqmCondnPath]=TransitionPath_InfHorz(PricePath0, ParamPath, T, V_final, StationaryDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, TransPathGeneralEqmEqns, Params, DiscountFactorParamNames, transpathoptions, simoptions, vfoptionspath);
wait(gpuDevice);
shootingSeconds=toc(solveTimer);
shootingResidual=gather(max(abs(GeneralEqmCondnPath.ZeroNetAssets)));
fprintf('Shooting: %.6f s, max bond residual=%.12g\n',shootingSeconds,shootingResidual);
if runAnderson
    maxRateDifference=gather(max(abs(PricePath.r-PricePath_Anderson.r)));
    fprintf('Maximum absolute difference in quarterly rates: %.12g\n',maxRateDifference);
end

% Now that we have the transition, calculate the value and policy functions for the transition path
[VPath,PolicyPath]=ValueFnOnTransPath_InfHorz(PricePath, ParamPath, T, V_final, Policy_final, Params, n_d, n_a, n_z, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptionspath);
% You can then use these to calculate the agent distribution for the transition path
AgentDistPath=AgentDistOnTransPath_InfHorz(StationaryDist_initial, PricePath, ParamPath, PolicyPath, n_d, n_a, n_z, pi_z, T, Params, transpathoptions, simoptions);

save GL2017A.mat

%% Figure 3
% load ./SavedOutput/GuerrieriLorenzoni2017_initial.mat
% load ./SavedOutput/GuerrieriLorenzoni2017_final.mat
% load ./SavedOutput/GuerrieriLorenzoni2017_transpath1.mat 

Fig3FnsToEvaluate.output = @(d, aprime,a,z) d*z; % y_it=n_it*theta_it Note that since gov budget is balanced every period it neither adds nor subtracts (unemployment benefits + interest payments on B=lump-sum tax revenue)
Fig3FnsToEvaluate.debt = @(d, aprime,a,z) -a*(a<0); % debt is (minus of) negative assets

AggVars_initial=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist_initial, Policy_initial, Fig3FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
AggVarsPath=EvalFnOnTransPath_AggVars_InfHorz(Fig3FnsToEvaluate,AgentDistPath,PolicyPath,PricePath,ParamPath, Params, T, n_d, n_a, n_z, d_grid, a_grid,z_grid, transpathoptions, simoptions);

Output_pch=([AggVars_initial.output.Mean, AggVarsPath.output.Mean]-AggVars_initial.output.Mean)/AggVars_initial.output.Mean;

figure(3)
% Borrowing limit
subplot(2,2,1); plot(0:1:T,[Params.phi_initial, ParamPath.phi])
title('borrowing constraint')
% household debt-to-GDP ratio
subplot(2,2,2); plot(0:1:T,[AggVars_initial.debt.Mean./AggVars_initial.output.Mean, AggVarsPath.debt.Mean./AggVarsPath.output.Mean])
title('household debt-to-annual-GDP ratio')
% interest rate
subplot(2,2,3); plot(0:1:T,100*(((1+[p_eqm_initial.r, PricePath.r]).^4)-1)) % converts to annual rate by compounding (not just multiplying by 4)
title('annual interest rate')
% output
subplot(2,2,4); plot(0:1:T,100*Output_pch) % 100* to present one percentage point as 1
title('output')
% ylabel('percent deviation from inital output in stationary eqm')
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure3.pdf'])

% Now a version that reproduces GL2017 exactly.
% Borrowing limit
subplot(2,2,1); plot(0:1:T,[Params.phi_initial, ParamPath.phi]./AnnualOutput_initial)
title('borrowing constraint as fraction-of-initial-annual-output')
% household debt-to-GDP ratio
subplot(2,2,2); plot(0:1:T,[AggVars_initial.debt.Mean, AggVarsPath.debt.Mean]./AggVars_initial.output.Mean)
title('household debt-to-initial-annual-GDP ratio')
% interest rate
subplot(2,2,3); plot(0:1:T,100*4*[p_eqm_initial.r, PricePath.r]) % converts to annual rate by compounding (not just multiplying by 4)
title('annual interest rate')
% output
subplot(2,2,4); plot(0:1:T,100*Output_pch) % 100* to present one percentage point as 1
% ylabel('percent deviation from inital output in stationary eqm')
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure3_GL2017.pdf'])


%% Figure 5
Fig5FnsToEvaluate.Consumption = @(d, aprime,a,z,r, v, B, Bprime) GuerrieriLorenzoni2017_ConsumptionFn(d, aprime, a, z,r, v, B, Bprime); % Consumption

AggVars_initial=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist_initial, Policy_initial, Fig5FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
AggVarsPath_GE=EvalFnOnTransPath_AggVars_InfHorz(Fig5FnsToEvaluate,AgentDistPath,PolicyPath,PricePath, ParamPath, Params, T, n_d, n_a, n_z, d_grid, a_grid,z_grid, transpathoptions, simoptions);
% Only debt limit reduction path
UnchangedPricePath.r=p_eqm_initial.r*ones(1,T);
[~,PolicyPath_partial_onlydebtlimit]=ValueFnOnTransPath_InfHorz(UnchangedPricePath, ParamPath, T, V_final, Policy_final, Params, n_d, n_a, n_z, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptionspath);
AgentDistPath_partial_onlydebtlimit=AgentDistOnTransPath_InfHorz(StationaryDist_initial, UnchangedPricePath, ParamPath, PolicyPath_partial_onlydebtlimit, n_d, n_a, n_z, pi_z, T, Params, transpathoptions, simoptions);
AggVarsPath_partial_onlydebtlimit=EvalFnOnTransPath_AggVars_InfHorz(Fig5FnsToEvaluate,AgentDistPath_partial_onlydebtlimit,PolicyPath_partial_onlydebtlimit,UnchangedPricePath, ParamPath, Params, T, n_d, n_a, n_z, d_grid, a_grid,z_grid, transpathoptions, simoptions);
% Only interest rate path
UnchangedParamPath.phi=Params.phi_initial*ones(1,T);
[~,PolicyPath_partial_onlyinterestrate]=ValueFnOnTransPath_InfHorz(PricePath, UnchangedParamPath, T, V_final, Policy_final, Params, n_d, n_a, n_z, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptionspath);
AgentDistPath_partial_onlyinterestrate=AgentDistOnTransPath_InfHorz(StationaryDist_initial, PricePath, UnchangedParamPath, PolicyPath_partial_onlyinterestrate, n_d, n_a, n_z, pi_z, T, Params, transpathoptions, simoptions);
AggVarsPath_partial_onlyinterestrate=EvalFnOnTransPath_AggVars_InfHorz(Fig5FnsToEvaluate,AgentDistPath_partial_onlyinterestrate,PolicyPath_partial_onlyinterestrate,PricePath, UnchangedParamPath, Params, T, n_d, n_a,n_z, d_grid, a_grid,z_grid, transpathoptions, simoptions);

AggVarsPath_GE_pch=100*(AggVarsPath_GE.Consumption.Mean-AggVars_initial.Consumption.Mean)./AggVars_initial.Consumption.Mean;
AggVarsPath_partial_onlydebtlimit_pch=100*(AggVarsPath_partial_onlydebtlimit.Consumption.Mean-AggVars_initial.Consumption.Mean)./AggVars_initial.Consumption.Mean;
AggVarsPath_partial_onlyinterestrate_pch=100*(AggVarsPath_partial_onlyinterestrate.Consumption.Mean-AggVars_initial.Consumption.Mean)./AggVars_initial.Consumption.Mean;

figure(5)
plot(0:1:T,[0,AggVarsPath_GE_pch], 0:1:T,[0,AggVarsPath_partial_onlydebtlimit_pch], 0:1:T,[0,AggVarsPath_partial_onlyinterestrate_pch])
title('Consumption Response Deviation')
legend('General eqm response','Partial eqm response to debt limit reduction','Partial eqm response to interest rate changes')
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure5.pdf'])


%% Figure 6
% Unlike the other figures relating to the transition, which just require
% the distribution of agents at each time period, this figure requires
% following individuals along the transition path based on where they
% started. Hence will use SimPanelValues_TransPath_InfHorz() rather than
% EvalFnOnTransPath_AggVars_InfHorz(); actually the later could/should also be used
% here, but want to show the different options available as part of VFI Toolkit.

% For each of the four transition paths simulate 100 paths drawing from the relevant initial percentile, then take mean.
% (Alternative would be a much bigger panel based on drawing from the actual inital stationary distribution, then 
% just restrict panel based on percentiles and take means, but this would involve much more computation time)
simoptions.numbersims=10^4;

% We are going to want the values for consumption
Fig6FnsToEvaluate.Consumption = @(d, aprime,a,z,r, v, B, Bprime) GuerrieriLorenzoni2017_ConsumptionFn(d, aprime, a, z,r, v, B, Bprime); % Consumption

% First, figure out the asset values that correspond to the percentiles
assetdist=cumsum(sum(StationaryDist_initial,2));
[~, prctileindexes]=min(abs(assetdist-(1:1:100)/100)); % prctilevalues_doublecheck should be approx equal to prctilevalues
% prctilevalues_doublecheck=assetdist(prctileindexes); % should give [0.01,0.02, etc up to 1]

% 1st percentile (note, the 1st percentile are going to be those closest to the borrowing constraint)
% Set up the appropriate inital distribution and simulate a panel data set (over the transition) from this.
InitialDist_1stpercentile=zeros(n_a,n_z,'gpuArray');
InitialDist_1stpercentile(prctileindexes(1),:)=StationaryDist_initial(prctileindexes(1),:)./sum(StationaryDist_initial(prctileindexes(1),:)); % Normalized version of agents holding the 1st-percentile amount of assets, I make sure they have the appropriate distribution over the exogenous shock dimension.
% Everything else is just completely standard
AggVars_initial=EvalFnOnAgentDist_AggVars_InfHorz(InitialDist_1stpercentile, Policy_initial, Fig6FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
SimPanelValues=SimPanelValues_TransPath_InfHorz(PolicyPath,PricePath, ParamPath, T, InitialDist_1stpercentile, n_d, n_a, n_z, pi_z, d_grid,a_grid,z_grid, Fig6FnsToEvaluate, Params, transpathoptions, simoptions);
% The line in the figure is just the mean for each time period of these (I am guessing), but expressed as 
% percent deviation from steady state. [Not obvious if I should take mean and then percent deviation, or 
% take percent deviation and then mean; have gone with the former.]
Fig6_1stPercentileTrace=(mean(SimPanelValues.Consumption,2)-AggVars_initial.Consumption.Mean)/AggVars_initial.Consumption.Mean;

% Now just repeat for 10th, 20th and 50th percentiles
InitialDist_10thpercentile=zeros(n_a,n_z,'gpuArray');
InitialDist_10thpercentile(prctileindexes(10),:)=StationaryDist_initial(prctileindexes(10),:)./sum(StationaryDist_initial(prctileindexes(10),:)); % Normalized version of agents holding the 1st-percentile amount of assets, I make sure they have the appropriate distribution over the exogenous shock dimension.
AggVars_initial=EvalFnOnAgentDist_AggVars_InfHorz(InitialDist_10thpercentile, Policy_initial, Fig6FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
SimPanelValues=SimPanelValues_TransPath_InfHorz(PolicyPath, PricePath, ParamPath, T, InitialDist_10thpercentile, n_d, n_a, n_z, pi_z, d_grid,a_grid,z_grid, Fig6FnsToEvaluate, Params, transpathoptions, simoptions);
Fig6_10thPercentileTrace=(mean(SimPanelValues.Consumption,2)-AggVars_initial.Consumption.Mean)/AggVars_initial.Consumption.Mean;
InitialDist_20thpercentile=zeros(n_a,n_z,'gpuArray');
InitialDist_20thpercentile(prctileindexes(20),:)=StationaryDist_initial(prctileindexes(20),:)./sum(StationaryDist_initial(prctileindexes(20),:)); % Normalized version of agents holding the 1st-percentile amount of assets, I make sure they have the appropriate distribution over the exogenous shock dimension.
AggVars_initial=EvalFnOnAgentDist_AggVars_InfHorz(InitialDist_20thpercentile, Policy_initial, Fig6FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
SimPanelValues=SimPanelValues_TransPath_InfHorz(PolicyPath, PricePath, ParamPath, T, InitialDist_20thpercentile, n_d, n_a, n_z, pi_z, d_grid,a_grid,z_grid, Fig6FnsToEvaluate, Params, transpathoptions, simoptions);
Fig6_20thPercentileTrace=(mean(SimPanelValues.Consumption,2)-AggVars_initial.Consumption.Mean)/AggVars_initial.Consumption.Mean;
InitialDist_50thpercentile=zeros(n_a,n_z,'gpuArray');
InitialDist_50thpercentile(prctileindexes(50),:)=StationaryDist_initial(prctileindexes(50),:)./sum(StationaryDist_initial(prctileindexes(50),:)); % Normalized version of agents holding the 1st-percentile amount of assets, I make sure they have the appropriate distribution over the exogenous shock dimension.
AggVars_initial=EvalFnOnAgentDist_AggVars_InfHorz(InitialDist_50thpercentile, Policy_initial, Fig6FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
SimPanelValues=SimPanelValues_TransPath_InfHorz(PolicyPath, PricePath, ParamPath, T, InitialDist_50thpercentile, n_d, n_a, n_z, pi_z, d_grid,a_grid,z_grid, Fig6FnsToEvaluate, Params, transpathoptions, simoptions);
Fig6_50thPercentileTrace=(mean(SimPanelValues.Consumption,2)-AggVars_initial.Consumption.Mean)/AggVars_initial.Consumption.Mean;

figure(6)
plot(0:1:T, [0; Fig6_1stPercentileTrace], 0:1:T, [0;Fig6_10thPercentileTrace], 0:1:T, [0;Fig6_20thPercentileTrace], 0:1:T, [0;Fig6_50thPercentileTrace])
title('Consumption Response by Percentile in Initial Wealth Distribution')
legend('1st percentile','10th percentile','20th percentile','50th percentile')
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure6.pdf'])


%% Figure 7
Fig7FnsToEvaluate.Employment = @(d, aprime,a,z) d; %n_it in notation of GL2017

Employment_initial=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist_initial, Policy_initial, Fig7FnsToEvaluate,Params, [],n_d, n_a, n_z, d_grid, a_grid,z_grid,simoptions);
EmploymentPath_GE=EvalFnOnTransPath_AggVars_InfHorz(Fig7FnsToEvaluate, AgentDistPath, PolicyPath,PricePath, ParamPath, Params, T, n_d, n_a, n_z, d_grid, a_grid,z_grid, transpathoptions, simoptions);

EmploymentPath_GE_pch=100*(EmploymentPath_GE.Employment.Mean-Employment_initial.Employment.Mean)./Employment_initial.Employment.Mean;

figure(7)
plot(0:1:T,[0, EmploymentPath_GE_pch])
title('Employment Response')
% saveas(gcf,['./SavedOutput/Graphs/GuerrieriLorenzoni_Figure7.pdf'])
