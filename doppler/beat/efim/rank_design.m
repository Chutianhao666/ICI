function rank_design()
% Exact frequency grid only for checks. The analytic sufficient condition
% for all initial phases uses asymmetry and the slot-difference gcd.
d=nchoosek(1:5,2);
f=fopen('rank_design.csv','w');assert(f>0)
fprintf(f,'slots,gcd,asymmetric,first_slot_repeat_hz,first_pair_exception_hz,rank_failures_1_583hz,peak_c1_100_583,hz_at_peak,peak_c1_450_550,mean_c1_squared_100_583\n');
for k=1:size(d,1)
 s=[0 d(k,:) 6];c=rail_slots(s);t=c.t;g=gcd(gcd(s(2),s(3)),s(4));
 asym=sum(s(2:3))~=sum(s([1 4]));crit=1/(2*(t(2)-t(1)));
 assert(crit>583)
 v=1:583;R=abs(mean(exp(2i*pi*t*v),1));
 bad=0;
 for hz=v
   [r,m]=phase_rank(t,hz);bad=bad+(r<3 || m<1e-10);
   if asym
     assert((r==3 && m>1e-10)==(mod(hz*g,1000)~=0))
   end
 end
 [mx,j]=max(R(100:end));fprintf(f,'%d%d%d%d,%d,%d,%.9g,%.9g,%d,%.12g,%d,%.12g,%.12g\n',s,g,asym,1000/g,crit,bad,mx,j+99,max(R(450:550)),mean(R(100:end).^2));
end
fclose(f);
% Independent stress test: exceptional fractional frequencies and symmetric
% degeneracies are excluded from the theorem, not silently classified.
n=0;
for last=4:12
 pairs=nchoosek(1:last-1,2);
 for j=1:size(pairs,1)
   s=[0 pairs(j,:) last];if sum(s(2:3))==last,continue;end
   c=rail_slots(s);g=gcd(gcd(s(2),s(3)),last);
   for hz=[50.25 100 125 200 250 1000/3 500 575.5 1000/g 1000]
     [r,m]=phase_rank(c.t,hz);
     assert((r==3 && m>1e-10)==(abs(hz*g/1000-round(hz*g/1000))>1e-10));
     n=n+1;
   end
 end
end
fprintf('%d non-symmetric mask/frequency checks passed.\n',n)
end
