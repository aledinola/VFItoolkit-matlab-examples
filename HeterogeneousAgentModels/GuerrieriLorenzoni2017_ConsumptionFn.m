function c=GuerrieriLorenzoni2017_ConsumptionFn(d_val, aprime_val, a_val, z_val,r, v, B, Bprime)
% Household consumption from the quarterly budget constraint.
% Current bonds a_val pay at face value. Next-period bonds aprime_val cost 1/(1+r) each.
% Government taxes cover benefits and maturing debt B, net of proceeds from issuing Bprime.

% The calibrated unemployment share is 0.0607 and the bond price is 1/(1+r).
tau=0.0607*v+B-(1/(1+r))*Bprime;
% Only unemployed households (z_val == 0) receive the benefit v.
tau_tilde=tau-v*(z_val==0);

c=a_val+z_val*d_val-tau_tilde-(1/(1+r))*aprime_val; % q=1/(1+r)

end
