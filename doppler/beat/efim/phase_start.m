function [est,nu,it,accepted,neval]=phase_start(c,W,e,t,v)
A=exp(c.u*[e e+t]);B=A\W;
B(2,:)=B(2,:).*exp(-2i*pi*v*c.t.');
C=reshape(B,4,[]);
[V,D]=eig(C'*C);[~,ix]=max(real(diag(D)));u=V(:,ix);
phi=-angle(u(2:end)*conj(u(1)));
[est,nu,it,accepted,neval]=refit_b(c,W,[e;t;0;v],true,phi);
end
