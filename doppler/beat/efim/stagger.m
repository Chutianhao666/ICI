function c=stagger(c)
% Illustrative symmetric design. Does not assert standardized DM-RS locations.
assert(c.M==8);
t=[2,11,14+4,14+9,28+4,28+9,42+2,42+11]'/14*1e-3;
c.t=t-mean(t);
c.V=exp(2i*pi*c.t*c.nu);
c.mu=real(mean(c.D,1).'*mean(c.V,1));
c.c2=(1+real(mean(c.D.^2,1).'*mean(c.V.^2,1)))/2;
c.vc=c.c2-c.mu.^2; c.vs=1-c.c2;
assert(max(abs(c.t+flipud(c.t)))<1e-15);
end
