function crb_compare(n)
% Ideal constant-delay and constant-Doppler experiment, no within-symbol ICI.
% theta and noise are paired across pilot schedules, frequencies and SNR.
if nargin==0,n=200;end
p=fileparts(mfilename('fullpath'));
f=fopen(fullfile(p,'matched_crb.csv'),'w');assert(f>0);
fprintf(f,'schedule,freq,trial,snr,gap,phi,sd_bound_ns,est_gap_ns,est_nu\n');
c=beat_model(4,10,10,1400);
for layout=1:2
 if layout==2,c=stagger(c);end
 h=product_setup(c);
 for freq=[100 300 450 500 550 900 950 990 1000 1010 1050 1100]
  rng(5346,'twister');
  for j=1:n
    gap=95+10*rand;off=40*(rand-.5);phi=2*pi*rand;
    W=exp(1i*2*pi*rand(1,c.M));
    Y=(exp(c.u*off)+10^(-8.7/20)*exp(1i*phi)*exp(c.u*(gap+off))*exp(-2i*pi*freq*c.t.')).*W;
    sd=efim_raw(c,gap,-freq,phi,-8.7,15,1);
    noise=(randn(size(Y))+1i*randn(size(Y)))/sqrt(2);
    for snr=[5 15]
      n0=10^(-snr/10); [t,v]=profiled_b(h,Y+sqrt(n0)*noise,n0);
      fprintf(f,'%d,%d,%d,%d,%.12g,%.12g,%.12g,%g,%g\n',layout,freq,j,snr,gap,phi,sd*10^((15-snr)/20),t,v);
    end
  end
  fprintf('%d %d done\n',layout,freq);
 end
end
fclose(f);
end
