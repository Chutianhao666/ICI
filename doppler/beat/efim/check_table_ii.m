function results=check_table_ii()
% Standalone MATLAB/Octave check of paper.pdf, Table II. No toolboxes needed.
% Column 2 is transcribed from the raw Python Monte Carlo scan, not rerun.
% Column 3 is the original small-delay limit. Column 4 is the finite bound.
% Column 5 is the maximum over a one-degree grid of the ORIGINAL phase.
% All delays and standard deviations are in ns. No files are modified.
c.K=72; c.M=8; c.u=-2i*pi*((-71:2:71)'*15000)*1e-9;
times=reshape(((0:3)'+[2 11]/14).',[],1)*1e-3;
tbar=mean(times);c.t=times-tbar;
b=10^(-8.7/20);snr=15-10*log10(1+b*b);N0=10^(-snr/10);
mc=[219.46619282 13.03819806 5.62306954 4.45073707 4.44497926 4.87642747 ...
    4.09596742 4.76456353 4.50270637 4.22386590 3.82883054 4.76671260 4.58056507 NaN];
results=zeros(14,7);k=0;
fprintf(' Hz     MC     limit    100 ns   max sd   deg   rank0\n')
for nu=[0:50:600 1000]
 k=k+1; phase=2*pi*nu*tbar;
 q=exp(2i*pi*nu*times);r=real(mean(q));
 J=2*c.M*sum(abs(c.u).^2)/N0*b^2*(1-r^2)/(1+b^2+2*b*r);
 [~,rk]=efim_raw(c,0,nu,phase,-8.7,snr,1);
 lim=1/sqrt(J);if rk<13 && nu~=0,lim=NaN;end
 val=arrayfun(@(p) efim_raw(c,100,nu,phase+p*pi/180,-8.7,snr,1),0:359);
 [mx,id]=max(val);
 results(k,:)=[nu mc(k) lim val(1) mx id-1 rk];
 fprintf('%4d %7.2f %7.2f %9.2f %8.2f %5d %5d\n',results(k,:))
end
assert(abs(results(2,4)-12.59513336)<1e-6)
assert(abs(results(11,4)-4.25706054)<1e-6)
fprintf('1000 Hz counterexample, zero phase AT THE TIME CENTROID\n')
for t=[0 100 10 1 .1]
 [sd,rk]=efim_raw(c,t,1000,0,-8.7,snr,1);
 fprintf('tau=%g ns   projected sd=%g ns   nuisance rank=%d\n',t,sd,rk)
end
end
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
