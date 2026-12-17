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
