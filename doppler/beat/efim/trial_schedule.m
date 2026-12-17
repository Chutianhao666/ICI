function trial_schedule(n)
if nargin==0,n=300;end
p=fileparts(mfilename('fullpath'));c=stagger(beat_model(4,10,10,1400));h=product_setup(c);
f=fopen(fullfile(p,'staggered.csv'),'w');assert(f>0);
fprintf(f,'freq,trial,truth,x,y,tau,nu\n');
for freq=[50 100 300 400 450 475 490 500 510 525 550 600 900 950 975 990 1000 1010 1025 1050 1100 1300]
 rng(8432,'twister');
 for k=1:n
   gap=95+10*rand;[Y,~,xy]=matched_rx(c,gap,freq,-8.7,15);
   [a,v]=profiled_b(h,Y,10^(-1.5));
   fprintf(f,[repmat('%.12g,',1,6) '%.12g\n'],freq,k,gap,xy,a,v);
 end
 fprintf('freq=%d\n',freq);
end
fclose(f);
end
