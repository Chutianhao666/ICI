function bridge_trial(layout,n)
% China 5G-R n1 uplink: 1970 MHz centre, 10 MHz channel, 30 kHz SCS.
% Compare fixed-zero and estimated differential-Doppler fits on identical pilots.
if nargin<2,n=200;end
slots=[0 2 4 6;0 1 4 6;0 1 2 3];s=slots(layout,:);
c=bridge_model(s);h=general_model(c);hc=general_model(c,-20:5:20,c.tau,0);
expected=(500/3.6)*1.970e9/299792458*c.bs(1)/c.los;
assert(abs(c.losHz-expected)<1e-9);
assert(abs(c.losHz-907.8581741)<.01);
% name, excess ns, reflection dB, differential Hz, direct-path pilot SNR
cases={'pair',280,-8.7,0,15;'pair',280,-8.7,-100,15;'pair',280,3,-100,15;
       'geo',280,-8.7,-100,15;'geo',280,-8.7,-1000,15;'geo',100,-8.7,-1000,15;
       'geo',100,-8.7,-1000,5;'station',280,-5.2,-100,15;'hilly',280,-8.7,-100,15;
       'tdld',NaN,NaN,NaN,15};
f=fopen(sprintf('bridge_%d%d%d%d.csv',s),'w');assert(f>0);
fprintf(f,'slots,case_id,kind,gap,echo_db,nu,snr,trial,x_m,y_m,tau_zero,tau_free,nu_free,it_zero,it_free,nmse_zero,nmse_free\n');
for k=1:size(cases,1)
 rng(331420+k,'twister');[kind,gap,db,nu,snr]=cases{k,:};n0=10^(-snr/10);
 for j=1:n
   [Y,T,site]=bridge_rx(c,kind,gap,db,nu,snr);
   [t,v,e]=general_score(hc,Y,n0);
   [a,ia,~,F]=refine_cpe(c,Y,[e;t;v],true,2001);
   assert(a(3)==0)
   [t,v,e]=general_score(h,Y,n0);
   [b,ib,~,G]=refine_cpe(c,Y,[e;t;v],false,2001);
   nerr=@(y) norm(y-T,'fro')^2/norm(T,'fro')^2;
   fprintf(f,'%d%d%d%d,%d,%s,%.9g,%.9g,%.9g,%d,%d,%.9g,%.9g,%.10g,%.10g,%.10g,%d,%d,%.10g,%.10g\n',s,k,kind,gap,db,nu,snr,j,site,a(2),b(2),b(3),ia,ib,nerr(F),nerr(G));
 end
 fprintf('layout %d case %d done\n',layout,k)
end
fclose(f);
end
