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
