function [tau,nu,it,accepted,neval]=refit_b(c,Y,p,phaseFree,startphase)
% Variable projection, continuous two-path fit with optional slot phase offsets.
% p: [e (ns); tau (ns); w (Hz); nu (Hz)]. First slot fixes the phase gauge.
K=c.K; M=c.M; y=Y(:);q=c.u;u=2i*pi*c.t.';
L=phaseFree*(M/2-1);
B=kron([zeros(1,L);eye(L)],ones(2,1));
if L==0,B=zeros(M,0);end
if nargin<5,startphase=zeros(L,1);end
p=[p(:); startphase(:)];
lo=[-20;20;-60;-600;-inf(L,1)];hi=[20;820;60;600;inf(L,1)];
sc=[20;60;30;50;.5*ones(L,1)];
z=repmat(q,M,1); w=kron(u.',ones(K,1)); W=kron(1i*B,ones(K,1));
[A,g,r]=reg(p,z,w,W,y);J0=sum(abs(r).^2);
accepted=0;neval=1;
for it=1:8
    pr=A*g; h=A(:,2)*g(2);
    J=[z.*pr,z.*h,w.*pr,w.*h,W.*pr].*sc.';
    J=J-A*(A\J);
    F=real(J'*J); b=real(J'*r);
    step=(F+1e-7*max(trace(F),1)*eye(size(F)))\b;
    active=(p==lo & step<0)|(p==hi & step>0);
    if any(active)
        F(active,:)=0;F(:,active)=0;b(active)=0;
        step=(F+1e-7*max(trace(F),1)*eye(size(F)))\b;
    end
    step=step/max(1,max(abs(step))/2);
    if norm(step)<1e-5,break;end
    for alpha=[1 .5 .25 .125 .0625]
        trial=min(hi,max(lo,p+alpha*step.*sc));
         neval=neval+1; [At,gt,rt]=reg(trial,z,w,W,y);cost=sum(abs(rt).^2);
        if cost<J0,break;end
    end
    if cost>=J0,break;end
    accepted=accepted+1;p=trial; A=At;g=gt;r=rt;J0=cost;
end
tau=p(2);nu=p(4);
end
function [A,g,r]=reg(p,z,w,W,y)
b=exp(z*p(1)+w*p(3)+W*p(5:end));
A=[b,b.*exp(z*p(2)+w*p(4))];
g=A\y;r=y-A*g;
end
