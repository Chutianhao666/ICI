function slot_test()
% All two-interior-slot choices with endpoints 0 and 6, plus consecutive control.
masks=[0 1 2 3; zeros(10,1) nchoosek(1:5,2) 6*ones(10,1)];
f=fopen('slot_test.csv','w'); assert(f>0);
fprintf(f,'slots,even_count,span_ms,rankX,min_projected,abs_c1,G,sd_100ns,sd_10ns,sd_1ns,sd_pointzero,rankN0\n');
for k=1:size(masks,1)
 s=masks(k,:);c=rail_slots(s);t=c.t;v=500;
 [r,m,z,g]=phase_rank(t,v);
 ne=sum(mod(s,2)==0);delta=t(2)-t(1);
 expected=abs(2*ne-4)/4*abs(cos(pi*v*delta));
 assert(abs(z-expected)<1e-12);
 assert((r==2)==(ne==4));assert(m>1e-6)
 [sd0,rk]=efim_raw(c,0,v,0,-8.7,15,1);
 bound=@(a) efim_raw(c,a,v,0,-8.7,15,1);
 b=arrayfun(bound,[100 10 1]);
 if ne==4
   assert(rk==12 && b(3)>9*b(2) && b(2)>9*b(1))
 else
   assert(rk==13 && abs(b(3)/sd0-1)<.001)
 end
 fprintf(f,'%d%d%d%d,%d,%.12g,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d\n',s,ne,1e3*range_local(t),r,m,z,g,b,sd0,rk);
end
fclose(f);
end
function x=range_local(t)
x=max(t)-min(t);
end
