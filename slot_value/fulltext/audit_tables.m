function audit_tables()
% Full-text numerical checks, run from this directory. No time unit is
% assigned to a Markov transition without a calibrated decision interval.
p00=[0 .9227 .8403 .7668 .7978]';p11=[1 .9485 .8571 .6975 .8875]';
p1=[1 .9209 .7670 .5676 .4647]';
pi1=(1-p00)./(2-p00-p11);
fid=fopen('markov.csv','w');
fprintf(fid,'tap,p00,p11,reported_p1,stationary_p1,balance_residual,implied_p11_if_keep_p00_p1\n');
for j=1:5
 a=(1-p1(j))*(1-p00(j));e=a-p1(j)*(1-p11(j));
 fprintf(fid,'%d,%.4f,%.4f,%.4f,%.8f,%.8f,%.8f\n',j,p00(j),p11(j),p1(j),pi1(j),e,1-a/p1(j));
 assert(j==1 || abs(e)>1e-3)
end
fclose(fid);
assert(abs(pi1(2)-.60015528)<1e-6)
fid=fopen('support.csv','w');
fprintf(fid,'GHz,kmh,scs_kHz,fd,alias_half,unknown_width,los_width,los_tolerance,alias_pair_los_limit,alias_pair_half_width_m,dmrs_gain_upper_band,dmrs_gain_db\n')
for a=[2.16 80; .465 371;1.97 350;1.97 500;2.1 350;2.1 500]'
 for df=[15000 30000]
  N=256;cp=18*ones(1,14);cp(1)=18+2*df/15000;if df==15000,cp(8)=20;end
  t=(cumsum(cp+N)-(N+1)/2)/(N*df);P=1/(t(12)-t(3));fd=1e9*a(1)*a(2)/3.6/299792458;
  q=fd-P/2;w=NaN;
  if q>=0,w=hypot(50,26-4.2)*q/sqrt(fd^2-q^2);end
  % Magnitude response of the normalized sum at the upper bound on
  % relative frequency. This is not the minimum over the whole band.
  g=abs(cos(pi*2*fd/P));
  fprintf(fid,'%.4f,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n',a,df/1000,fd,P/2,4*fd,2*fd,-q,q,w,g,20*log10(g));
 end
end
fclose(fid);
% Conditional on a perfectly compensated first path, normalized two-pilot sum.
fid=fopen('coherent.csv','w');fprintf(fid,'scs_kHz,difference_Hz,power_factor,relative_dB\n');
for df=[15000 30000]
 T=(9*274+2*(df==15000))/(256*df);
 for nu=[0 170 320 650 1/(2*T) 900 1200]
  power=cos(pi*T*nu)^2;
  if power<1e-24,power=0;end
  fprintf(fid,'%d,%.8f,%.8g,%.6f\n',df/1000,nu,power,10*log10(power));
 end
end
fclose(fid);
end
