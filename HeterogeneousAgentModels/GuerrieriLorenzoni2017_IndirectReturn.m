function [value,hours]=GuerrieriLorenzoni2017_IndirectReturn(ap,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega,nhours)
% Maximize the example's one-period return over an equally spaced hours grid.
%
% Inputs match the example's return, with the number of hours points replacing d.
% Outputs are the conditional maximum and the hours attaining it.

q=1/(1+r);
net=a-0.0607*v-B+q*Bprime+v*(z==0)-q*ap;
lo=0;
hi=nhours-1;
if z>0 && ap>=-phi
    % The return is concave in hours. The continuous optimum lies between
    % the last positive and first nonpositive marginal return on the grid.
    while hi-lo>1
        mid=floor((lo+hi)/2);
        d=mid/(nhours-1);
        c=net+z*d;
        if c<=0 || z*(1-d)^eta > psi/(1-omega)*c^gamma
            lo=mid;
        else
            hi=mid;
        end
    end
else
    hi=0;
end
hours=lo/(nhours-1);
value=GuerrieriLorenzoni2017_ReturnFn(hours,ap,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega);
other=hi/(nhours-1);
alt=GuerrieriLorenzoni2017_ReturnFn(other,ap,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega);
if alt>value
    value=alt;
    hours=other;
end

end %end function
