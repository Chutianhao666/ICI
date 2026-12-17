function slot_holdout(n)
% New, off-grid geometry with all masks using the same observations' random inputs.
% Pool each band with a uniform design distribution, not a train trajectory prior.
if nargin==0,n=400;end
N0=10^(-1.5);
f=fopen('slot_holdout.csv','w');assert(f>0);
fprintf(f,'slots,band,trial,truth_ns,abs_hz,drift_db,full,fit,fit_v,it\n')
bands=[475 525;100 450];
for s=[0 2 4 6;0 1 4 6;0 1 3 6;0 1 2 3]'
 c=rail_slots(s);h=general_model(c);
 for band=1:2
   rng(915060+band,'twister')
   for j=1:n
     gap=75+50*rand; v=bands(band,1)+diff(bands(band,:))*rand;
     drift=4*(2*rand-1);
     Y=matched_rx(c,gap,v,-8.7,15,620,-inf,drift);
     [t,b,e]=general_score(h,Y,N0);[x,it]=refine_cpe(c,Y,[e;t;b]);
     fprintf(f,'%d%d%d%d,%d,%d,%.12g,%.12g,%.12g,%d,%.12g,%.12g,%d\n',s,band,j,gap,v,drift,t,x(2),x(3),it);
   end
 end
 fprintf('holdout slots %d%d%d%d done\n',s)
end
fclose(f);
end
