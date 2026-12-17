function [r,k]=beat_fit(c,P)
% Input P is real pilot power. Remove the known noise floor before passing P.
% Rows of r: centered Fourier, unconstrained LS, physically constrained LS.
z=(c.D.'*P*c.V)/numel(P); p=mean(P(:)); q=real(z); b=imag(z); x=q-p*c.mu;
S0=x.^2+b.^2;
[~,i0]=max(S0(:));
A=x./c.vc;B=b./c.vs;
S=x.*A+b.*B+p^2;
[~,i1]=max(S(:));i2=i1;k=0;
if p-c.mu(i1)*A(i1)<hypot(A(i1),B(i1))
    % Only infeasible LS maxima need an exact boundary check. Each remaining
    % unconstrained score upper bounds the respective constrained optimum.
    best=-inf;
    while true
        [v,j]=max(S(:)); if v<=best,break;end
        if p-c.mu(j)*A(j)>=hypot(A(j),B(j))
            i2=j;break
        end
        k=k+1;
        val=boundary_score(p,q(j),b(j),c.mu(j),c.c2(j));
        if val>best,best=val;i2=j;end
        S(j)=-inf;
    end
end
[i,j]=ind2sub(size(S),[i0;i1;i2]);
r=[reshape(c.tau(i),3,1),reshape(c.nu(j),3,1)];
end
function score=boundary_score(p,q,b,mu,c2)
% On boundary the shape is 1+cos(theta-phi), unknown nonnegative scale.
% z=tan(phi/2). Maximize positive-part (a+d*z+h*z^2)^2/(g+j*z^2+l*z^4).
a=p+q;d=2*b;h=p-q; g=1+2*mu+c2;j=6*(1-c2);l=1-2*mu+c2;
z=roots([-d*l,h*j-2*a*l,0,2*h*g-a*j,d*g]);
z=real(z(abs(imag(z))<1e-7*(1+abs(z))));
phi=[2*atan(z);pi;0];co=cos(phi);si=sin(phi);
score=max(max(0,p+q*co+b*si).^2./(1+2*mu*co+c2*co.^2+(1-c2)*si.^2));
end
