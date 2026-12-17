function c=bridge_model(slots)
% Normal CP, 30 kHz. Six PRBs of comb-2 uplink pilots, one receive branch.
% Times referenced to the centre of the observation (not the first pilot).
c.fc=2.1e9;c.speed=500/3.6;c.light=299792458;c.df=30e3;c.N=256;
cp=18*ones(1,14);cp(1)=22;fs=c.N*c.df;
assert(sum(cp+c.N)==fs*.0005)
m=(cumsum(cp+c.N)-(c.N+1)/2)/fs;
t=reshape((slots(:)*.0005+m([3 12])).',[],1);
c.t=t-(min(t)+max(t))/2;c.M=numel(t);
c.K=36;c.f=(-35:2:35)'*c.df;c.u=-2i*pi*c.f*1e-9;
c.tau=20:10:820;c.nu=-2000:20:2000;
c.bs=[1000 100 25];c.los=norm(c.bs);
c.fd=c.speed*c.fc/c.light;c.losHz=c.fd*c.bs(1)/c.los;
end
