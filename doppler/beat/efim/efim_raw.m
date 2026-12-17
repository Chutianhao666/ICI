function [sd,rankN,J,sv]=efim_raw(c,tau,nu,phi,db,snr,kind)
% Known noise power, deterministic path gains per tone. Delay unit is ns.
% Raw complex Gaussian observations. First common phase = 0 sets the gauge.
% kind=1: free per pilot, 2: per slot + common CFO, 3: no phase nuisance.
K=c.K; M=c.M; N0=10^(-snr/10);
z=repmat(c.u,M,1); w=kron(2i*pi*c.t,ones(K,1));
u=ones(K*M,1);v=exp(z*tau+w*nu);
r=v*10^(db/20)*exp(1i*phi); y=u+r;
d=z.*r; % derivative wrt relative delay
Q=[u,1i*u,v,1i*v,w.*r,z.*y];
if kind==1
    B=kron(eye(M),ones(K,1));Q=[Q,1i*y.*B(:,2:end)];
elseif kind==2
    B=kron(eye(M/2),ones(2*K,1));Q=[Q,w.*y,1i*y.*B(:,2:end)];
end
% Arbitrary true pilot phases cancel by blockwise unitary invariance.
A=[real(Q);imag(Q)]; b=[real(d);imag(d)];
A=A./max(sqrt(sum(A.^2,1)),eps);
[U,S,~]=svd(A,'econ');s=diag(S);sv=s(end);rankN=sum(s>1e-11*s(1));
V=U(:,1:rankN);
J=(2/N0)*norm(b-V*(V'*b))^2;
sd=1/sqrt(J);
end
