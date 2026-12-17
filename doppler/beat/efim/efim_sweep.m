function efim_sweep()
p=fileparts(mfilename('fullpath'));c=beat_model;
fq=[0 5 25 50 100 125 150 250 300 400 450 475 490 500 510 525 550 600 750 900 950 975 990 1000 1010 1025 1050 1100 1250 1350];
snr=15;db=-8.7;N0=10^(-snr/10);P=1;Q=10^(db/10);
fac=2*c.M*sum(abs(c.u).^2)/N0;
ph=2*pi*((0:47)+.37)/48;
f=fopen(fullfile(p,'fisher.csv'),'w');
fprintf(f,'nu_hz,phi,tau_ns,rankN,sv_min,sd_ns,J_numeric,J_ext,relative_error\n');
worst=0;worst2=0;ct=0;
for nu=fq
 r=mean(exp(2i*pi*nu*c.t));
 for phi=ph
  g=real(exp(1i*phi)*r);
  theory=fac*P*Q*(1-g^2)/(P+Q+2*sqrt(P*Q)*g);
  for tau=[0 1e-5 .01 1 100]
    [sd,rk,J,sv]=efim_raw(c,tau,nu,phi,db,snr,1);
    rel=abs(J-theory)/max(1e-30,theory);
    if tau==0
       reg=(rk==6+c.M-1);
       if reg,ct=ct+1;worst=max(worst,rel);end
    elseif reg && tau==.01,worst2=max(worst2,rel);
    end
    fprintf(f,'%g,%.12g,%g,%d,%.12g,%.12g,%.12g,%.12g,%.12g\n',nu,phi,tau,rk,sv,sd,J,theory,rel);
  end
 end
end
fclose(f);
fprintf('%d regular cases, max endpoint error %.5g, at .01 ns %.5g\n',ct,worst,worst2);
assert(ct>1000 && worst<1e-9);
% R1 and G are for two different criteria. Negative frequencies have the same absolute values.
f=fopen(fullfile(p,'kernels.csv'),'w');
fprintf(f,'hz,R1,G,worst_J_scale,worst_sd_ns_continuation,regular_generic\n');
for nu=0:1362
 q=exp(2i*pi*nu*c.t);R=abs(mean(q));G=(1-abs(mean(q.^2)))/2;
 h=(1-R^2)*(P+Q)/(P+Q+2*sqrt(P*Q)*R);
 J=fac*P*Q*h/(P+Q);
 assert(1-R^2>=G-1e-12);
 rk=rank([ones(8,1),real(q),imag(q),c.t.*imag(exp(1i*.73)*q)],1e-12);
 fprintf(f,'%d,%.12g,%.12g,%.12g,%.12g,%d\n',nu,R,G,h,1/sqrt(J),rk==4);
end
fclose(f);
% Design proxy only, not standards compliance. Omit degenerate exact frequency.
f=fopen(fullfile(p,'design.csv'),'w');fprintf(f,'separation_symbols,lo,hi,worst_R1,hz_of_worst_R1,min_G,hz_of_min_G\n');
for delta=1:13
  t=((0:3)'+[0 delta]/14)*1e-3;
  for band=[100 600;100 1362;350 600;60 350]'
    grid=band(1):band(2);grid(grid==1000)=[];
    a=exp(2i*pi*t(:)*grid); [r,k]=max(abs(mean(a,1)));[g,i]=min((1-abs(mean(a.^2,1)))/2);
    fprintf(f,'%d,%d,%d,%.12g,%d,%.12g,%d\n',delta,band(1),band(2),r,grid(k),g,grid(i));
  end
end
fclose(f);
end
