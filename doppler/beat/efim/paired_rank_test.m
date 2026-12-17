function paired_rank_test()
% Full-phase rank over 3 to 7 active slots. For each comb, compare the
% analytic rule with the projected two-column SVD, including symmetric masks.
f=fopen('paired_rank.csv','w');assert(f>0);
fprintf(f,'scs_khz,nslots,nmasks,tests,losses,disagreements,min_nonzero_singular,band_edge_hz\n')
for scs=[15 30]
 for n=3:7
   masks=nchoosek(1:8,n-1);ct=0;lost=0;diff=0;ms=inf;
   for m=1:size(masks,1)
     s=[0 masks(m,:)];g=s(2);for j=3:n,g=gcd(g,s(j));end
     if scs==15,c=rail_slots(s);else,c=bridge_model(s);end
     T=1e-3*15/scs;edge=5/(12*(c.t(2)-c.t(1)));
     v0=1/(g*T);
     hz=[0 50 100 125 147.53 200 250 1000/3 375 450 475 500 525 575 600 1000 1200 edge v0 2*v0];
     hz=unique(round(hz(hz<=edge+1e-8)*1e9)/1e9);
     for v=hz
        ct=ct+1; [r,u]=phase_rank(c.t,v);
        truth=abs(v*g*T-round(v*g*T))>1e-9;
        regular=(r==3 && u>1e-9);
        if truth,ms=min(ms,u);else,lost=lost+1;end
        diff=diff+(truth~=regular);
     end
   end
   fprintf(f,'%d,%d,%d,%d,%d,%d,%.10g,%.10g\n',scs,n,size(masks,1),ct,lost,diff,ms,edge);
   assert(diff==0)
 end
end
fclose(f);
end
