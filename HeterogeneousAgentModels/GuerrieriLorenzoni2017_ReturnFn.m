function F=GuerrieriLorenzoni2017_ReturnFn(d_val, aprime_val, a_val, z_val,r, gamma, psi, eta, phi, v,B,Bprime,omega)
% Household period utility for hours d_val and next-period bonds aprime_val.
% omega scales leisure utility. The flexible-price example sets omega to zero.
% The consumption and return functions use the same government budget.

% The calibrated unemployment share is 0.0607 and the bond price is 1/(1+r).
tau=0.0607*v+B-(1/(1+r))*Bprime;
% Only unemployed households (z_val == 0) receive the benefit v.
tau_tilde=tau-v*(z_val==0);

F=-Inf;
c=a_val+z_val*d_val-tau_tilde-(1/(1+r))*aprime_val; % q=1/(1+r)
if c>0
    % Note: this won't work if gamma=1 or eta=1
    F=(c^(1-gamma))/(1-gamma)+(1/(1-omega))*psi*((1-d_val)^(1-eta))/(1-eta);
end

% A bond choice below the borrowing limit is infeasible.
if aprime_val<-phi 
    F=-Inf;
end

end
