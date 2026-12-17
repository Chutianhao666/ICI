function lowband(n)
% Treat 900 MHz as an example, not a mandatory spectrum allocation.
if nargin==0,n=300;end
c=beat_model(4,10,10,1400);c.fc=900e6;d=stagger(c);
h=product_setup(c);g=product_setup(d);
f=fopen('lowband.csv','w');assert(f>0)
fprintf(f,'freq,trial,truth,raw,stagger,diagonal,pilot_ici_over_noise\n')
for v=[100 300 450 500 550]
 rng(42963,'twister');
 for j=1:n
   gap=95+10*rand;st=rng;
   [Y,D,~,~,ic]=matched_rx(c,gap,v,-8.7,15);
   rng(st);W=matched_rx(d,gap,v,-8.7,15);
   t=profiled_b(h,Y,10^(-1.5));u=profiled_b(g,W,10^(-1.5));a=profiled_b(h,D,10^(-1.5));
   fprintf(f,'%d,%d,%.12g,%g,%g,%g,%.12g\n',v,j,gap,t,u,a,ic);
 end
end
fclose(f);
end
