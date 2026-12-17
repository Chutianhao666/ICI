function [x,it,cost,fit]=refine_cpe(c,Y,x,lockNu,nuMax)
if nargin<4,lockNu=false;end
if nargin<5,nuMax=1800;end
% Free phase per symbol. Optionally seed phases from the three grid parameters.
if numel(x)==3
    R=exp(c.u*[x(1) x(1)+x(2)])\Y;R(2,:)=R(2,:).*exp(-2i*pi*x(3)*c.t.');
    [V,D]=eig(R'*R);[~,ix]=max(real(diag(D)));a=V(:,ix);
    x=[x(:);-angle(a(2:end)*conj(a(1)))];
end
K=c.K;M=c.M;y=Y(:);lambda=1e-5;
z=repmat(c.u,M,1);w=kron(2i*pi*c.t,ones(K,1));P=kron(eye(M),ones(K,1));P=P(:,2:end);
sc=[20;40;30;.1*ones(M-1,1)];
if lockNu,sc(3)=0;end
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
        if xx(2)>1 && xx(2)<1500 && abs(xx(3))<nuMax && abs(xx(1))<1500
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
if nargout>3,fit=reshape(y-r,K,M);end
end
function [r,F,b]=res(x,y,z,w,P)
u=exp(z*x(1)+1i*P*x(4:end));F=[u,u.*exp(z*x(2)+w*x(3))];
b=F\y;r=y-F*b;
end
