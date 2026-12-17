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
     [out,it,cost]=solve(c,Y,x);
     fprintf(f,'%d,%d,%d,%g,%g,%.12g,%.12g,%d,%.12g\n',nu,k,m,x(2:3),out(2:3),it,cost);
   end
 end
 fprintf('receiver %g complete\n',nu)
end
fclose(f);
end
function [x,it,cost]=solve(c,Y,x)
K=c.K;M=c.M;y=Y(:);lambda=1e-5;
z=repmat(c.u,M,1);w=kron(2i*pi*c.t,ones(K,1));P=kron(eye(M),ones(K,1));P=P(:,2:end);
sc=[20;40;30;.1*ones(M-1,1)];
   [r,F,b]=res(x,y,z,w,P); cost=norm(r)^2;
   for it=1:40
     h=F(:,2)*b(2);a=y-r;
     D=[z.*a,z.*h,w.*h,1i*P.*a].*sc.';
     D=D-F*(F\D);
     H=real(D'*D);g=real(D'*r);
     ok=false;
     for j=1:12
        step=(H+lambda*eye(M+2))\g;
        xx=x+sc.*step;
        if xx(2)>1 && xx(2)<1500 && abs(xx(3))<1800 && abs(xx(1))<1500
           [rr,FF,bb]=res(xx,y,z,w,P);
           nc=norm(rr)^2;
           if nc<cost
             gain=cost-nc;cost=nc;x=xx;r=rr;F=FF;b=bb;ok=true;lambda=max(lambda/4,1e-10);break;
           end
        end
        lambda=lambda*10;
     end
     if ~ok || gain<1e-11*cost, break;end
   end
end
function [r,F,b]=res(x,y,z,w,P)
u=exp(z*x(1)+1i*P*x(4:end));F=[u,u.*exp(z*x(2)+w*x(3))];
b=F\y;r=y-F*b;
end
