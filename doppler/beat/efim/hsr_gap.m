function [tau_ns,nu_hz,e_ns,score]=hsr_gap(Y,N0,exhaustive)
% Estimate a two-path relative delay and Doppler from 72-by-M complex pilots.
% Y must be divided by unit-modulus pilot symbols. N0 is E|noise|^2 per bin.
% Common timing +/-20 ns. 15 kHz SCS, comb-2, symbols 2 & 11 in each slot.
% No arguments: deterministic synthetic test, no toolbox or other file needed.
% With inputs: [dt,df,e] = hsr_gap(Y,N0) or hsr_gap(Y,N0,true) for full grid.
if nargin==0
    c=beat_model(4);a=exp(c.u*5);b=exp(c.u*105);
    Y=(a+0.37*exp(1i*.72)*b*exp(-2i*pi*150*c.t.')).*exp(1i*(1:8).^2);
    N0=0;exhaustive=true;
elseif nargin<2
    error('Specify the noise power per pilot.');
elseif nargin<3
    exhaustive=false;
end
assert(size(Y,1)==72 && mod(size(Y,2),2)==0 && size(Y,2)>=4 && isscalar(N0) && N0>=0);
c=beat_model(size(Y,2)/2);h=product_setup(c);
if exhaustive
    [tau_ns,nu_hz,e_ns,score]=product_b(h,Y,N0);
else
    [tau_ns,nu_hz,e_ns,score]=profiled_b(h,Y,N0);
end
if nargin==0
    fprintf('Noiseless demo: tau=%g ns, relative Doppler=%g Hz, e=%g ns\n',tau_ns,nu_hz,e_ns);
    assert(tau_ns==100 && nu_hz==-150 && e_ns==5);
end
end
function c=beat_model(slots,dtau,dnu,nuMax,block)
if nargin<1,slots=4;end
if nargin<2,dtau=10;end
if nargin<3,dnu=10;end
if nargin<4,nuMax=600;end
if nargin<5,block=1;end
c.K=72;c.M=2*slots;c.fc=2.1e9;
t=((0:slots-1)'+[2 11]/14).'; c.t=(t(:)-mean(t(:)))*1e-3;
c.f=((-72:2:70)'+1)*15e3;c.f=mean(reshape(c.f,block,[]),1).';c.u=-2i*pi*c.f*1e-9;
c.tau=20:dtau:820;c.nu=-nuMax:dnu:nuMax;
c.D=exp(c.u*c.tau); c.V=exp(2i*pi*c.t*c.nu);
c.mu=real(mean(c.D,1).'*mean(c.V,1));
c.c2=(1+real(mean(c.D.^2,1).'*mean(c.V.^2,1)))/2;
c.vc=c.c2-c.mu.^2; c.vs=1-c.c2; assert(min(c.vc(:))>1e-10);
end

function p=product_setup(c)
p=product_model(c,-20:5:20,c.tau,c.nu);
end

function h=product_model(c,es,ts,vs)
h.es=es;h.ts=ts;h.vs=vs;h.M=c.M;
[v,~,i]=unique([es;ts(:)+es]);
h.D=exp(c.u*v(:).')/sqrt(numel(c.f)); h.idx=reshape(i,numel(ts)+1,[]);
V=exp(2i*pi*c.t*vs); h.V=V/c.M;
mu=real(mean(exp(c.u*ts),1)).';
L=real(mean(V,1)); L2=real(mean(V.^2,1));
h.add=1./(2*(1+mu.^2)); h.sub=1./(2*(1-mu.^2));
h.coef=2*(mu./(1+mu.^2))*L;
h.cinv=1./(2+2*mu.^2*L2-8*(mu.^2./(1+mu.^2))*L.^2);
h.sinv=1./(2-2*mu.^2*L2);
end

function [t,v,e,peak]=product_b(h,Y,n0,T,V,E)
if nargin<4,T=1:numel(h.ts);V=1:numel(h.vs);E=1:numel(h.es);end
nT=numel(T);nV=numel(V);nE=numel(E);
Z=h.D'*Y;
p=Z(h.idx(1,E),:);
r=reshape(Z(reshape(h.idx(T+1,E),[],1),:),nT,nE,[]);
a=reshape(mean(abs(p).^2,2),1,1,nE)-n0;
d=reshape(mean(abs(r).^2,3),nT,1,nE)-n0;
M=conj(r).*reshape(p,1,nE,[]);
b=permute(reshape(reshape(M,nT*nE,[])*h.V(:,V),nT,nE,nV),[1 3 2]);
base=(a+d).^2.*h.add(T)+(a-d).^2.*h.sub(T);
S=base+(2*real(b)-h.coef(T,V).*(a+d+n0./(2*h.add(T)))).^2.*h.cinv(T,V)+4*imag(b).^2.*h.sinv(T,V);
[peak,k]=max(S(:));[i,j,l]=ind2sub([nT,nV,nE],k);
t=h.ts(T(i));v=h.vs(V(j));e=h.es(E(l));
end

function [t,v,e,peak]=profiled_b(h,Y,n0)
% Evaluate the same analytic projection on a coarse grid and a fine patch.
T=1:4:numel(h.ts); V=1:4:numel(h.vs);E=1:2:numel(h.es);
[t0,v0,e0]=product_b(h,Y,n0,T,V,E);
[t,v,e,peak]=product_b(h,Y,n0,find(abs(h.ts-t0)<=40),...
    find(abs(h.vs-v0)<=40),find(abs(h.es-e0)<=10));
end
