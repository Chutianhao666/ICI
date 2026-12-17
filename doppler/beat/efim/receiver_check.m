function receiver_check(n)
% Match source conventions. Independent per-symbol CPE. No oracle data given to seeds.
if nargin==0,n=300;end
c=beat_model(4,10,10,1400);h=product_setup(c);M=c.M;
b=10^(-8.7/20);N0=(1+b^2)*10^(-1.5);tbar=(1.5+6.5/14)*1e-3;
f=fopen('receiver.csv','w');assert(f>0);
fprintf(f,'nu,trial,method,init_tau,init_nu,fit_tau,fit_nu,it,cost\n');
for nu=[0 50 100 200 300 400 500 600 1000]
 rng(99127,'twister');
 target=exp(c.u*20)+b*exp(c.u*120)*exp(2i*pi*nu*(c.t.'+tbar));
 for k=1:n
   phase=2*pi*rand(M,1);
   Y=target.*exp(1i*phase.')+sqrt(N0/2)*(randn(size(target))+1i*randn(size(target)));
   for m=0:2
     if m==0
       x=[20;100;nu;phase(2:end)-phase(1)];
     else
       if m==1
         o=beat_fit(c,abs(Y).^2-N0);e=0;t=o(3,1);v=o(3,2);
       else
         [t,v,e]=profiled_b(h,Y,N0);
       end
       R=exp(c.u*[e e+t])\Y;R(2,:)=R(2,:).*exp(-2i*pi*v*c.t.');
       [V,D]=eig(R'*R);[~,ix]=max(real(diag(D)));a=V(:,ix);
       x=[e;t;v;-angle(a(2:end)*conj(a(1)))];
     end
     [out,it,cost]=refine_cpe(c,Y,x);
     fprintf(f,'%d,%d,%d,%g,%g,%.12g,%.12g,%d,%.12g\n',nu,k,m,x(2:3),out(2:3),it,cost);
   end
 end
 fprintf('receiver %g complete\n',nu)
end
fclose(f);
end
