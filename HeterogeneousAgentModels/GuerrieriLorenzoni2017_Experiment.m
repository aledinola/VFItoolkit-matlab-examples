function GuerrieriLorenzoni2017_Experiment(stage, baseline, nFine, fiscalSensitivity, hoursPoints, seedCSV)
% Diagnose the flexible-price transition from a saved shooting workspace.
%
% INPUTS
% stage selects 'original', 'endpoints', 'solve', 'probe', 'jacobian',
% 'polish', or 'verify'. 'exportInputs' creates the portable input snapshot.
% baseline is either the compact benchmark input file or GL2017A.mat.
% nFine is the number of internal bond choices per coarse interval.
% fiscalSensitivity uses the Markov-implied unemployment share for tax only.
% hoursPoints optionally maximizes hours inside the period return on this grid.
% seedCSV optionally supplies a 150-row quarterlyRate column as the starting path.
%
% Outputs and checkpoints are written to the current working directory.

if nargin<3
    nFine=25;
end
if nargin<4
    fiscalSensitivity=false;
end
if nargin<5
    hoursPoints=0;
end
if nargin<6
    seedCSV="";
end
s=load(baseline,'a_grid','d_grid','z_grid','pi_z','n_z','n_d','T','Params_initial', ...
    'Params_final','StationaryDist_initial','StationaryDist_final','V_initial','V_final', ...
    'Policy_initial','Policy_final','PricePath','PricePath0','ParamPath', ...
    'vfoptions','vfoptionspath','simoptions','transpathoptions','DiscountFactorParamNames');
if strcmp(stage,'exportInputs')
    s=cpuInputs(s);
    save('GuerrieriLorenzoni2017_benchmark_inputs.mat','-struct','s');
    return
end
s.ReturnFn=@(d,aprime,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega) GuerrieriLorenzoni2017_ReturnFn(d,aprime,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega);
s.a_grid=gather(s.a_grid(:));
s.vfoptions.verbose_advice=0;
s.vfoptionspath.localsearch=0;
s.transpathoptions.verbose=0;
if strcmp(stage,'original')
    for name=["initial","final"]
        e.par=s.("Params_"+name);
        e.w=s.("StationaryDist_"+name);
        e.V=s.("V_"+name);
        e.p=s.("Policy_"+name);
        fprintf('\nOriginal %s\n',name);
        noShock(s,e);
        checkHousehold(s,e.par,e.V,e.p,find(s.a_grid>=-e.par.phi,1),1);
        findEndpoint(s,e.par);
    end
    return
end

s.a_grid=unique([s.a_grid;-s.ParamPath.phi(:);-s.Params_initial.phi]);
s.vfoptions.ngridinterp=nFine;
s.vfoptionspath.ngridinterp=nFine;
s.simoptions.ngridinterp=nFine;
s.simoptions.tolerance=1e-12;
if fiscalSensitivity
    % B enters only the tax formula in ReturnFn. Shift its tax intercept by
    % the missing benefits and retain the original bond supply for clearing.
    taxShift=(s.Params_initial.pi_eu/(s.Params_initial.pi_eu+s.Params_initial.pi_ue)-0.0607)*s.Params_initial.v;
else
    taxShift=0;
end
tag=sprintf('endpoints_%d_%d',nFine,fiscalSensitivity);
if hoursPoints>0
    s.hoursPoints=hoursPoints;
    s.n_d=0;
    s.d_grid=[];
    s.Params_initial.nhours=hoursPoints;
    s.Params_final.nhours=hoursPoints;
    s.ReturnFn=@(aprime,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega,nhours) GuerrieriLorenzoni2017_IndirectReturn(aprime,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega,nhours);
    tag=sprintf('%s_h%d',tag,hoursPoints);
end
if strcmp(stage,'endpoints')
    for name=["initial","final"]
        par=s.("Params_"+name);
        par.B=par.B+taxShift;
        timer=tic;
        e=findEndpoint(s,par);
        fprintf('%s seconds %.3f r %.15g holdings gap %+.12g\n',name,toc(timer),e.par.r,e.gap);
        noShock(s,e);
        checkHousehold(s,e.par,e.V,e.p,find(s.a_grid>=-e.par.phi,1),1);
        endpoints.(name)=e;
        save(tag,'endpoints','nFine','taxShift');
    end
    return
end
runTransition(stage,s,tag,seedCSV);
end %end function

function s=cpuInputs(s)
for name=string(fieldnames(s))'
    item=s.(name);
    if isstruct(item)
        s.(name)=cpuInputs(item);
    elseif isa(item,'gpuArray')
        s.(name)=gather(item);
    end
end
end %end function

function e=stationary(s,par)
n=numel(s.a_grid);
[e.V,e.p]=ValueFnIter_InfHorz(s.n_d,n,s.n_z,s.d_grid,s.a_grid,s.z_grid,s.pi_z, ...
    s.ReturnFn,par,s.DiscountFactorParamNames,[],s.vfoptions);
e.w=StationaryDist_InfHorz(e.p,s.n_d,n,s.n_z,s.pi_z,s.simoptions);
e.par=par;
e.gap=gather(sum(e.w.*s.a_grid,'all'))-par.Bprime;
end %end function

function best=findEndpoint(s,par)
center=par.r;
width=5e-5;
for expand=1:10
    par.r=center-width;
    lo=stationary(s,par);
    par.r=center+width;
    hi=stationary(s,par);
    if lo.gap<=0 && hi.gap>=0
        break
    end
    width=2*width;
end
assert(lo.gap<=0 && hi.gap>=0,'Could not bracket stationary excess demand.');
best=lo;
if abs(hi.gap)<abs(best.gap)
    best=hi;
end
for iter=1:40
    par.r=(lo.par.r+hi.par.r)/2;
    e=stationary(s,par);
    fprintf('endpoint phi %.6f r %.14f gap %+.10g\n',par.phi,par.r,e.gap);
    if abs(e.gap)<abs(best.gap)
        best=e;
    end
    if e.gap>0
        hi=e;
    else
        lo=e;
    end
    if abs(best.gap)<1e-5 || hi.par.r-lo.par.r<2e-13
        break
    end
end
fprintf('bracket [%.14g, %.14g] residuals [%+.9g, %+.9g]\n',lo.par.r,hi.par.r,lo.gap,hi.gap);
end %end function

function [res,p,w,V]=replay(s,initial,terminal,r,phi)
T=numel(r);
price.r=r(:)';
params.phi=phi(:)';
n=numel(s.a_grid);
[V,p]=ValueFnOnTransPath_InfHorz(price,params,T,terminal.V,terminal.p,terminal.par, ...
    s.n_d,n,s.n_z,s.d_grid,s.a_grid,s.z_grid,s.pi_z,s.DiscountFactorParamNames,s.ReturnFn,s.transpathoptions,s.vfoptionspath);
w=AgentDistOnTransPath_InfHorz(initial.w,price,params,p,s.n_d,n,s.n_z,s.pi_z,T, ...
    terminal.par,s.transpathoptions,s.simoptions);
choices=decode(s,p);
w=gather(w);
res=reshape(sum(choices(:,:,1:end-1).*w(:,:,1:end-1),[1 2]),[],1)-terminal.par.Bprime;
end %end function

function choices=decode(s,p)
n=numel(s.a_grid);
row=1+(s.n_d>0);
lo=reshape(gather(p(row,:,:,:)),n,s.n_z,[]);
weight=(reshape(gather(p(row+1,:,:,:)),n,s.n_z,[])-1)/(s.vfoptions.ngridinterp+1);
choices=s.a_grid(lo)+weight.*(s.a_grid(min(lo+1,n))-s.a_grid(lo));
end %end function

function noShock(s,e)
clock=tic;
r=repmat(e.par.r,s.T,1);
[res,p,w,V]=replay(s,e,e,r,repmat(e.par.phi,s.T,1));
choices=decode(s,p);
stationaryChoice=decode(s,e.p);
dist=gather(e.w);
stock=sum(dist.*s.a_grid,'all')-e.par.Bprime;
flow=sum(dist.*stationaryChoice,'all')-e.par.Bprime;
tv=reshape(sum(abs(w-dist),[1 2]),[],1)/2;
policyGap=(choices(:,:,1)-stationaryChoice).*dist;
[largest,idx]=max(abs(policyGap),[],'all','linear');
[ia,iz]=ind2sub(size(dist),idx);
fprintf(['no-shock: inherited stock %+.12g stationary choice %+.12g q1 %+.12g ' ...
    'min/max choices gap [%+.12g,%+.12g] max TV %.10g q2 TV %.10g ' ...
    'max weighted q1 policy difference %.12g at (%d,%d) seconds %.3f\n'], ...
    stock,flow,res(1),min(res),max(res),max(tv),tv(2),largest,ia,iz,toc(clock));
if largest>1e-12
    checkHousehold(s,e.par,V(:,:,2),p(:,:,:,1),ia,iz);
end
end %end function

function checkHousehold(s,par,Vnext,policy,ia,iz)
n=numel(s.a_grid);
v=gather(Vnext);
z=gather(s.z_grid(iz));
probs=gather(s.pi_z(iz,:));
ev=v(:,probs>0)*probs(probs>0)';
fine=interp1(1:n,s.a_grid,linspace(1,n,(n-1)*(1+s.vfoptions.ngridinterp)+1))';
if s.n_d==0
    d=linspace(0,1,s.hoursPoints);
else
    d=gather(s.d_grid(:))';
end
continuation=par.beta*interp1(s.a_grid,ev,fine);
resources=s.a_grid(ia)+z*d-(0.0607*par.v+par.B-par.Bprime/(1+par.r))+par.v*(z==0);
leisure=par.psi*(1-d).^(1-par.eta)/(1-par.eta)/(1-par.omega);
q=gather(policy(:,ia,iz));
row=1+(s.n_d>0);
j=(q(row)-1)*(s.vfoptions.ngridinterp+1)+q(row+1);
if s.n_d==0
    [~,policyHours]=GuerrieriLorenzoni2017_IndirectReturn(fine(j),s.a_grid(ia),z,par.r,par.gamma,par.psi,par.eta,par.phi,par.v,par.B,par.Bprime,par.omega,s.hoursPoints);
    laborIdx=round(policyHours*(s.hoursPoints-1))+1;
else
    laborIdx=q(1);
end
best=-Inf;
h=1;
labor=1;
policyValue=-Inf;
% Evaluate every pair, in blocks to bound memory on refined grids.
for first=1:512:numel(fine)
    ids=first:min(first+511,numel(fine));
    c=resources-fine(ids)/(1+par.r);
    rhs=max(c,realmin).^(1-par.gamma)/(1-par.gamma)+leisure+continuation(ids);
    rhs(c<=0 | fine(ids)<-par.phi)=-Inf;
    [candidate,idx]=max(rhs,[],'all','linear');
    if candidate>best
        best=candidate;
        [local,labor]=ind2sub(size(rhs),idx);
        h=ids(local);
    end
    if j>=first && j<=ids(end)
        policyValue=rhs(j-first+1,laborIdx);
    end
end
fprintf('exhaustive (%d,%d): bonds %.12g hours %.8g toolkit %.12g %.8g utility loss %.12g\n', ...
    ia,iz,fine(h),d(labor),fine(j),d(laborIdx),best-policyValue);
end %end function

function runTransition(stage,s,tag,seedCSV)
data=load(tag,'endpoints');
initial=data.endpoints.initial;
terminal=data.endpoints.final;
checkpoint=['best_' tag '.mat'];
options=struct('type','II','memory',5,'safeguard',1,'warmup',2,'regularization',1e-10,'maxiter',180,'verbose',1);
factor=1e-4;
best=Inf;
evaluations=0;
runningBest=[];
clock=tic;
phi=s.ParamPath.phi;
rate=gather(s.PricePath.r(:));
rate(end)=terminal.par.r;
if isfile(checkpoint)
    saved=load(checkpoint);
    rate=gather(saved.rate);
    best=saved.best;
end
if strlength(seedCSV)>0
    seed=readtable(seedCSV);
    rate=seed.quarterlyRate(:);
    assert(numel(rate)==s.T && all(isfinite(rate)));
    rate(end)=terminal.par.r;
end
if strcmp(stage,'verify')
    [res,p,w,V]=replay(s,initial,terminal,rate,phi);
    price.r=rate(:)';
    if s.n_d==0
        f.Aprime=@(aprime,a,z) aprime;
    else
        f.Aprime=@(d,aprime,a,z) aprime;
    end
    agg=EvalFnOnTransPath_AggVars_InfHorz(f,w,p,price,s.ParamPath,terminal.par,s.T,s.n_d,...
        numel(s.a_grid),s.n_z,s.d_grid,s.a_grid,s.z_grid,s.transpathoptions,s.simoptions);
    carried=reshape(sum(w(:,:,2:end).*s.a_grid,[1 2]),[],1)-terminal.par.Bprime;
    public=gather(agg.Aprime.Mean);
    [~,q]=max(abs(res));
    choices=decode(s,p);
    fprintf('verified q%d %+.12g next minus choice max %.12g toolkit aggregate agreement %.12g mass error %.12g\n',...
        q,res(q),max(abs(carried-res)),max(abs(reshape(public(1:numel(res)),[],1)-res-terminal.par.Bprime)),...
        max(abs(sum(w,[1 2])-1),[],'all'));
    validate(s,initial,terminal,rate,p,w,V,q,res);
    assert(all(isfinite(res)) && max(abs(sum(w,[1 2])-1),[],'all')<1e-10);
    assert(max(abs(reshape(public(1:numel(res)),[],1)-res-terminal.par.Bprime))<1e-10);
    % Some impossible states have dummy policies. Check feasibility on support.
    slack=choices(:,:,1:end-1)+reshape(phi(1:end-1),1,1,[]);
    support=w(:,:,1:end-1)>0;
    assert(min(slack(support))>=-1e-10);
    result=table((1:s.T)',rate,[res;NaN],[carried;NaN],'VariableNames',...
        {'quarter','quarterlyRate','chosenMinusSupply','nextHoldingsMinusSupply'});
    writetable(result,['verified_' tag '.csv']);
    return
end
if strcmp(stage,'probe')
    base=replay(s,initial,terminal,rate,phi);
    [~,q]=max(abs(base));
    for delta=[-1e-5,-1e-6,1e-6,1e-5,1e-4]
        trial=rate;
        trial(q)=trial(q)+delta;
        res=replay(s,initial,terminal,trial,phi);
        fprintf('perturb q%d dr=%+.9g own %+.12g -> %+.12g max %.10g\n',q,delta,base(q),res(q),max(abs(res)));
    end
    return
end
if strcmp(stage,'polish')
    % Resolve the remaining violations with a fresh local rate response.
    % All residual rows enter the fit and every quarter is checked each time.
    base=replay(s,initial,terminal,rate,phi);
    outside=find(abs(base)>=1e-4);
    if isempty(outside)
        fprintf('Path already passes with maximum residual %.12g\n',max(abs(base)));
        return
    end
    n=numel(base);
    cols=unique(min(n,max(1,outside+(-2:2))));
    h=1e-4;
    J=zeros(n,numel(cols));
    for k=1:numel(cols)
        up=rate;
        down=rate;
        up(cols(k))=up(cols(k))+h;
        down(cols(k))=down(cols(k))-h;
        J(:,k)=(replay(s,initial,terminal,up,phi)-replay(s,initial,terminal,down,phi))/(2*h);
    end
    [U,S,V]=svd(J,'econ');
    singular=diag(S);
    ridge=max(0.2*median(singular),1e-5);
    inverse=zeros(n);
    inverse(cols,:)=0.65*V*diag(singular./(singular.^2+ridge^2))*U';
    options.maxiter=18;
    options.memory=3;
    options.regularization=1e-3;
    fprintf('Local Jacobian: %d rates, %d violations, construction %.2f s\n',numel(cols),numel(outside),toc(clock));
elseif strcmp(stage,'jacobian')
    % A fixed finite-difference preconditioner for the same Anderson solver.
    % Interpolate impulse responses across dates after aligning the impulse.
    % Measure the first six dates individually during the tightening.
    columns=[1:8,12,20,35,60,90,120,140,145:149];
    base=replay(s,initial,terminal,rate,phi);
    n=numel(base);
    response=zeros(n,numel(columns));
    h=0.0005;
    for k=1:numel(columns)
        trial=rate;
        trial(columns(k))=trial(columns(k))+h;
        response(:,k)=(replay(s,initial,terminal,trial,phi)-base)/h;
    end
    J=zeros(n);
    for j=1:n
        left=find(columns<=j,1,'last');
        right=find(columns>=j,1);
        offsets=(1:n)'-j;
        jl=interp1((1:n)'-columns(left),response(:,left),offsets,'linear',0);
        jr=interp1((1:n)'-columns(right),response(:,right),offsets,'linear',0);
        weight=(j-columns(left))/max(columns(right)-columns(left),1);
        J(:,j)=jl*(1-weight)+jr*weight;
    end
    [U,S,V]=svd(J,'econ');
    singular=diag(S);
    floorValue=0.05*median(singular);
    inverse=V*diag(singular./(singular.^2+floorValue^2))*U';
    fprintf('Jacobian singular values min/median/max %.6g %.6g %.6g, construction %.2f s\n',min(singular),median(singular),max(singular),toc(clock));
elseif ~strcmp(stage,'solve')
    error('Unknown stage %s',stage)
end
if ~isfile(checkpoint)
    guess=gather(s.PricePath0.r(:));
    guess(end)=terminal.par.r;
    evaluate(guess(1:end-1));
end
evaluate(rate(1:end-1));
saved=load(checkpoint,'rate');
start=gather(saved.rate);
% Preserve the benchmark's device for the outer iteration. The final
% six-date correction was estimated and applied in host double precision.
if ~strcmp(stage,'polish')
    start=gpuArray(start);
end
if any(strcmp(stage,{'jacobian','polish'}))
    map=@(r,e) r-inverse*e;
else
    map=@(r,e) r-factor*e;
end
try
    [~,~,out]=AndersonAcceleration(@evaluate,map,@distance,start(1:end-1),1e-4,options);
    fprintf('iterations %d, rejected %d, converged %d\n',out.iterations,out.nrejectedsteps,out.converged);
catch ex
    if ~strcmp(ex.identifier,'GL2017:Stall')
        rethrow(ex)
    end
    fprintf('%s\n',ex.message);
end
fprintf('stage %s best %.12g evaluations %d seconds %.2f\n',stage,best,evaluations,toc(clock));

    function res=evaluate(r)
        candidate=[r(:);terminal.par.r];
        res=replay(s,initial,terminal,candidate,phi);
        [score,q]=max(abs(res));
        assert(all(isfinite(res)));
        evaluations=evaluations+1;
        if score<best
            best=score;
            record=struct('rate',candidate,'res',res,'best',best);
            save(checkpoint,'-struct','record');
        end
        runningBest(end+1)=best;
        fprintf('eval %d %.1fs worst q%d %+.10g best %.10g\n',evaluations,toc(clock),q,res(q),best);
    end

    function score=distance(e)
        score=max(abs(e));
        if strcmp(stage,'jacobian') && evaluations>12 && score>5*best
            error('GL2017:Stall','Rate updates moved over five times above the checkpointed best residual.')
        end
        if evaluations>65 && best>=0.95*runningBest(end-60) && score>=1e-4
            error('GL2017:Stall','Best residual improved less than 5%% in the last 60 evaluations.')
        end
    end
end %end function

function validate(s,initial,terminal,rate,p,w,V,q,res)
% Cross-check the public transition command and selected household optima.
opt=s.transpathoptions;
opt.GEnewprice=2;
opt.GEnewprice2.howtoupdate={'ZeroNetAssets','r',0,0.0001};
opt.anderson.maxiter=1;
opt.anderson.safeguard=1;
if s.n_d==0
    f.Aprime=@(aprime,a,z) aprime;
else
    f.Aprime=@(d,aprime,a,z) aprime;
end
ge.ZeroNetAssets=@(Aprime,Bprime) Aprime-Bprime;
price.r=rate(:)';
[returned,g]=TransitionPath_InfHorz(price,s.ParamPath,s.T,terminal.V,initial.w,s.n_d,numel(s.a_grid), ...
    s.n_z,s.d_grid,s.a_grid,s.z_grid,s.pi_z,s.ReturnFn,f,ge,terminal.par,s.DiscountFactorParamNames,opt,s.simoptions,s.vfoptionspath);
fprintf('public Anderson command: max returned residual %.12g max returned price change %.12g\n',...
    max(abs(g.ZeroNetAssets)),max(abs(returned.r(:)-rate(:))));
if max(abs(res))<1e-4
    assert(max(abs(returned.r(:)-rate(:)))<1e-14);
    assert(max(abs(g.ZeroNetAssets(:)-res(:)))<1e-10);
end
for t=unique([1 6 q s.T-1])
    par=terminal.par;
    par.phi=s.ParamPath.phi(t);
    par.r=rate(t);
    [~,idx]=max(w(:,:,t),[],'all','linear');
    [ia,iz]=ind2sub([numel(s.a_grid),s.n_z],idx);
    fprintf('quarter %d, largest mass state: ',t);
    checkHousehold(s,par,V(:,:,t+1),p(:,:,:,t),ia,iz);
end
end %end function
