function [Y,clean,site]=bridge_rx(c,kind,gap,db,nu,snr)
% Controlled two-ray profiles, fixed 3-D geometry (single bounce) or
% extra taps. TDL-D is a PDP-based sensitivity test only, not a target pair.
t=c.t.'; N=c.N; a=c.speed; C=c.light; fc=c.fc; B=c.bs;
site=[NaN NaN]; rel=0; delays=0; gain=1;
if strcmp(kind,'tdld')
 % TR 38.901 7.7.2, TDL-D. LOS reference power normalized to one.
 % https://github.com/NVlabs/sionna/blob/v1.2.1/src/sionna/phy/channel/tr38901/models/TDL-D.json
 delays=100*[0 0 .035 .612 1.363 1.405 1.804 2.596 1.775 4.042 7.937 9.424 9.708 12.525];
 gain=10.^(([-.2 -13.5 -18.8 -21 -22.8 -17.9 -20.1 -21.9 -22.9 -27.8 -23.6 -24.8 -30 -27.7]+.2)/20);
elseif strcmp(kind,'station')
 delays=[0 280 620];gain=10.^([0 -5.2 -8.2]/20);rel=[0 nu -300];
elseif strcmp(kind,'hilly')
 delays=[0 280 620 1100];gain=10.^([0 -8.7 -19.4 -20.3]/20);rel=[0 nu -300 -700];
else
 delays=[0 gap];gain=[1 10^(db/20)];rel=[0 nu];
end
if strcmp(kind,'geo')
 % Place the reflector at antenna height on the opposite side of the track.
 ux=(nu+c.losHz)/c.fd;assert(abs(ux)<1)
 dir=[ux -sqrt(1-ux^2) 0];L=c.los+C*gap*1e-9;
 S=dir*(L^2-c.los^2)/(2*(L-dir*B.'));
 site=S(1:2);dist=@(x,P) sqrt((P(1)-x).^2+P(2)^2+P(3)^2);
 extra=@(time) dist(a*time,S)+norm(B-S)-dist(a*time,B);
 assert(abs(extra(0)*1e9/C-gap)<1e-5)
 assert(abs(-fc*(extra(1e-5)-extra(-1e-5))/(2e-5*C)-nu)<.001)
end
% Midpoint symbols on the 512-point, 15.36 MHz NR n1 grid. The direct
% geometric motion is removed. Only the 36 DM-RS tones in the 6-PRB
% allocation are energized; data REs and the other PRBs are silent.
dt=((0:N-1)'-(N-1)/2)/(N*c.df); tt=t+dt;
pilotBins=(-36:2:34)';
bins=1+mod(pilotBins,N);fu=-2i*pi*pilotBins*c.df*1e-9;
assert(numel(bins)==c.K && numel(unique(bins))==c.K);
X=exp(1i*pi/4+1i*pi/2*randi([0 3],c.K,c.M));
e=40*(rand-.5);rot=exp(2i*pi*rand(1,c.M)+2i*pi*(100*rand-50)*tt);
W=zeros(N,c.M);Z=W;
for k=1:numel(delays)
 tau=delays(k);
 if k==1
    p=ones(size(tt));
 elseif strcmp(kind,'geo')
    tau=extra(t)*1e9/C;p=exp(-2i*pi*fc*(extra(tt)-extra(0))/C);
 elseif strcmp(kind,'tdld')
    p=zeros(size(tt));
    for l=1:16
      p=p+exp(2i*pi*(rand+(c.fd*cos(2*pi*rand)-c.losHz)*tt))/4;
    end
 else
    p=exp(2i*pi*rel(k)*tt);
 end
 Z(bins,:)=X.*exp(fu*(tau+e));
 W=W+gain(k)*exp(2i*pi*rand)*ifft(Z,[],1).*p;
end
Y0=fft(W.*rot,[],1);clean=Y0(bins,:).*conj(X);
Y=clean+sqrt(10^(-snr/10)/2)*(randn(size(clean))+1i*randn(size(clean)));
end
