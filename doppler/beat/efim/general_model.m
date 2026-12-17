function h=general_model(c,es,ts,vs)
% General (possibly asymmetric) time pattern; frequencies still centered.
if nargin==1,es=-20:5:20;ts=c.tau;vs=c.nu;end
h.es=es;h.ts=ts;h.vs=vs;h.M=c.M;
[v,~,i]=unique([es;ts(:)+es]);
h.D=exp(c.u*v(:).')/sqrt(numel(c.f));h.idx=reshape(i,numel(ts)+1,[]);
q=exp(2i*pi*c.t*vs);h.V=q/c.M;
u=real(mean(exp(c.u*ts),1)).';l=mean(q,1);d=mean(q.^2,1);
h.add=1./(2*(1+u.^2));h.sub=1./(2*(1-u.^2));
h.coef=2*(u./(1+u.^2))*l;
f=8*u.^2./(1+u.^2);
A=2+2*u.^2*real(d)-f*(real(l).^2);
B=2-2*u.^2*real(d)-f*(imag(l).^2);
C=2*u.^2*imag(d)-f*(real(l).*imag(l));
det0=A.*B-C.^2;assert(min(det0(:))>1e-12);
h.i11=B./det0;h.i22=A./det0;h.i12=-C./det0;
end
