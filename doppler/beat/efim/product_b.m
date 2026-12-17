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
