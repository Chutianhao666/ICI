function slot_full(mode,n)
% Exhaustive 81 x 121 x 9 grid; then free CPE refinement and power baseline.
if nargin<1,mode=0;end
if nargin<2,n=400;end
f=fopen(sprintf('slot_full_%d.csv',mode),'w');assert(f>0);
fprintf(f,'slots,hz,trial,truth_ns,full,full_v,fit,fit_v,iterations,power,power_fit,power_iterations\n')
N0=10^(-1.5);
for s=[0 2 4 6;0 1 4 6;0 1 3 6;0 1 2 3]'
 c=rail_slots(s);h=general_model(c);
 % Power fit requires symmetric times. Use a real 2x2 centered cosine/sine
 % Gram for every mask instead of discarding the imaginary moments.
 q=c.D.'*ones(c.K,c.M)*exp(2i*pi*c.t*c.nu)/(c.M*c.K);
 q2=(c.D.^2).'*ones(c.K,c.M)*exp(4i*pi*c.t*c.nu)/(c.M*c.K);
 aa=.5+.5*real(q2)-real(q).^2;dd=.5-.5*real(q2)-imag(q).^2;
 ad=.5*imag(q2)-real(q).*imag(q);
 det0=aa.*dd-ad.^2;assert(min(det0(:))>0)
 vv=exp(2i*pi*c.t*c.nu);
 for v=500
   rng(34337+v+mode*600,'twister')
   for j=1:n
     gap=95+10*rand;
     Y=matched_rx(c,gap,v,-8.7,15,620,-inf,mode*4);
     [t,b,e]=general_score(h,Y,N0);
     [x,it]=refine_cpe(c,Y,[e;t;b]);
     P=abs(Y).^2;z=c.D.'*(P-mean(P(:)))*vv/numel(P);
     S=(dd.*real(z).^2+aa.*imag(z).^2-2*ad.*real(z).*imag(z))./det0;
     [~,idx]=max(S(:));[i,k]=ind2sub(size(S),idx);
     [w,iw]=refine_cpe(c,Y,[0;c.tau(i);c.nu(k)]);
     fprintf(f,'%d%d%d%d,%d,%d,%.12g,%d,%d,%.12g,%.12g,%d,%d,%.12g,%d\n',s,v,j,gap,t,b,x(2),x(3),it,c.tau(i),w(2),iw);
   end
 end
 fprintf('full mode %d slots %d%d%d%d done\n',mode,s)
end
fclose(f);
end
