function F=GuerrieriLorenzoni2017_ReturnFn(d_val, aprime_val, a_val, z_val,r, gamma, psi, eta, phi, v,B,Bprime,omega)
% GUERRIERILORENZONI2017_RETURNFN Evaluate household utility for a given labor and bond choice.
%
% INPUTS:
% d_val:      Scalar hours worked, between zero and one.
% aprime_val: Scalar next-quarter bond holdings.
% a_val:      Scalar current bond holdings.
% z_val:      Scalar labor productivity, zero for an unemployed household.
% r:          Scalar quarterly net interest rate.
% gamma:      Scalar curvature of utility from consumption, different from one.
% psi:        Scalar weight on utility from leisure.
% eta:        Scalar curvature of utility from leisure, different from one.
% phi:        Scalar borrowing limit, with feasible bonds satisfying aprime_val >= -phi.
% v:          Scalar quarterly unemployment benefit.
% B:          Scalar government bonds maturing this quarter.
% Bprime:     Scalar government bonds issued this quarter.
% omega:      Scalar leisure-utility adjustment, zero under flexible prices.
%
% OUTPUTS:
% F: Scalar period utility, with -Inf for nonpositive consumption or excess borrowing.

% Taxes use the example's calibrated unemployment share of 0.0607 for benefit spending.
% Maturing debt adds to taxes and the proceeds from new issues reduce them.
tau=0.0607*v+B-(1/(1+r))*Bprime;
% Only unemployed households (z_val == 0) receive the benefit v.
tau_tilde=tau-v*(z_val==0);

F=-Inf;
c=a_val+z_val*d_val-tau_tilde-(1/(1+r))*aprime_val; % q=1/(1+r)
if c>0
    F=(c^(1-gamma))/(1-gamma)+(1/(1-omega))*psi*((1-d_val)^(1-eta))/(1-eta);
end

% A bond choice below the borrowing limit is infeasible.
if aprime_val<-phi 
    F=-Inf;
end

end %end function
