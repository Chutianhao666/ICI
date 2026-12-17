function c=bridge_model(slots)
% China 5G-R NR n1 uplink configuration: 1965-1975 MHz, 10 MHz channel.
% 30 kHz SCS is a valid n1 configuration; 24 RB fit in 10 MHz.
% The simulated UE allocation is 6 PRBs, carrying 36 comb-2 DM-RS tones.
% The 512-point FFT / 15.36 MHz rate represents the 10 MHz NR carrier grid.
% Times are referenced to the centre of the observation.
c.fc=1.970e9;c.channelBW=10e6;c.maxRB=24;c.allocRB=6;
c.speed=500/3.6;c.light=299792458;c.df=30e3;c.N=512;c.Fs=c.N*c.df;
cp=36*ones(1,14);cp(1)=44;
assert(sum(cp+c.N)==c.Fs*.0005)
m=(cumsum(cp+c.N)-(c.N+1)/2)/c.Fs;
t=reshape((slots(:)*.0005+m([3 12])).',[],1);
c.t=t-(min(t)+max(t))/2;c.M=numel(t);
c.K=36;c.f=(-36:2:34)'*c.df;c.u=-2i*pi*c.f*1e-9;
c.tau=20:10:820;c.nu=-2000:20:2000;
c.bs=[1000 100 25];c.los=norm(c.bs);
c.fd=c.speed*c.fc/c.light;c.losHz=c.fd*c.bs(1)/c.los;
assert(c.maxRB*12*c.df<=c.channelBW+1e-9)
assert(c.allocRB<=c.maxRB && c.K==c.allocRB*6)
end
