function rail_prior(n)
% Reuse geometry-case seeds. Compare with the same free-nu fit, only
% limiting the initializer to angle-feasible candidates. No truth input.
if nargin==0,n=200;end
fid=fopen('rail_prior.csv','w');assert(fid>0);
fprintf(fid,'slots,case_id,trial,tau_prior,nu_prior,it_prior\n');
for s=[0 2 4 6;0 1 4 6;0 1 2 3]'
 c=bridge_model(s);
 grid=c.nu(abs(c.nu+c.losHz)<=c.fd);
 h=general_model(c,-20:5:20,c.tau,grid);
 cases=[280 -100 15;280 -1000 15;100 -1000 15;100 -1000 5];
 for k=4:7
   gap=cases(k-3,1);nu=cases(k-3,2);snr=cases(k-3,3);
   rng(331420+k,'twister');
   for i=1:n
     Y=bridge_rx(c,'geo',gap,-8.7,nu,snr);
     [t,v,e]=general_score(h,Y,10^(-snr/10));
     [x,it]=refine_cpe(c,Y,[e;t;v],false,2001);
     fprintf(fid,'%d%d%d%d,%d,%d,%.12g,%.12g,%d\n',s,k,i,x(2:3),it);
   end
 end
 fprintf('prior %d%d%d%d done\n',s)
end
fclose(fid);
end
