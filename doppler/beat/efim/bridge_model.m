function c=bridge_model(slots)
% China 5G-R uplink carrier and a 10 MHz NR-like channel configuration.
% 1965-1975 MHz UL (centre 1970 MHz), 30 kHz SCS, 24-PRB carrier.
% The simulated UE occupies 6 PRBs with comb-2 DM-RS (36 pilot REs).
% Normal CP; times referenced to the centre of the observation.
c.fc=1.970e9;c.speed=500/3.6;c.light=299792458;c.df=30e3;
c.BW=10e6;c.nRB=24;c.userRB=6;c.N=512;c.fs=c.N*c.df;
cp=36*ones(1,14);cp(1)=44;
assert(sum(cp+c.N)==c.fs*.0005)
m=(cumsum(cp+c.N)-(c.N+1)/2)/c.fs;
t=reshape((slots(:)*.0005+m([3 12])).',[],1);
c.t=t-(min(t)+max(t))/2;c.M=numel(t);
c.K=36;c.f=(-35:2:35)'*c.df;c.u=-2i*pi*c.f*1e-9;
c.tau=20:10:820;c.nu=-2000:20:2000;
c.bs=[1000 100 25];c.los=norm(c.bs);
c.fd=c.speed*c.fc/c.light;c.losHz=c.fd*c.bs(1)/c.los;
end
