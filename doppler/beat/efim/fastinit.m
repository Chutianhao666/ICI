function [t,v,e]=fastinit(h,Y,n0)
% One fixed timing plane, e=0. Use only to seed the free-timing refit.
Z=h.D'*Y; r=Z(h.idx(2:end),:); p=Z(h.idx(1),:);
a=mean(abs(p).^2)-n0; d=mean(abs(r).^2,2)-n0;
b=(conj(r).*p)*h.V;
base=(a+d).^2.*h.add+(a-d).^2.*h.sub;
S=base+(2*real(b)-h.coef.*(a+d+n0./(2*h.add))).^2.*h.cinv+4*imag(b).^2.*h.sinv;
[~,k]=max(S(:));[i,j]=ind2sub(size(S),k);
t=h.ts(i);v=h.vs(j);e=0;
end
