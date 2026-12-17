function local_test(n)
% Oracle initialization for a local CRB check only, not a practical receiver.
if nargin==0,n=500;end
c=beat_model; K=c.K; M=c.M; N=K*M;
z=repmat(c.u,M,1);w=kron(2i*pi*c.t,ones(K,1));P=kron(eye(M),ones(K,1));P=P(:,2:end);
sc=[20;40;30;.1*ones(M-1,1)];
f=fopen('local.csv','w');assert(f>0)
fprintf(f,'nu,trial,tau,nu_fit,e,it,sd_bound_ns,cost,boundary\n');
for nu=[0 50 100 200 300 400 500 600 1000]
 rng(135798,'twister');sd=efim_raw(c,100,nu,0,-8.7,15,1);
 target=1+10^(-8.7/20)*exp(100*z+nu*w);
 for k=1:n
   y=target+sqrt(10^(-1.5)/2)*(randn(N,1)+1i*randn(N,1));
   x=[0;100;nu;zeros(M-1,1)];lambda=1e-5;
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
   fprintf(f,'%g,%d,%.12g,%.12g,%.12g,%d,%.12g,%.12g,%d\n',nu,k,x(2),x(3),x(1),it,sd,cost,x(2)<1.01 || x(2)>1499.99);
 end
 fprintf('local %d Hz done\n',nu)
end
fclose(f);
end
function [r,F,b]=res(x,y,z,w,P)
u=exp(z*x(1)+1i*P*x(4:end));F=[u,u.*exp(z*x(2)+w*x(3))];
b=F\y;r=y-F*b;
end
