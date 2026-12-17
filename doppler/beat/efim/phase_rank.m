function [r,smin,c1,G]=phase_rank(t,nu)
% Rank H(phi)=4 for EVERY phase iff rank([X,T])=5.
% X=[1 cos sin], T=[t cos,t sin]. Unit rms time makes smin dimensionless.
t=t(:)-mean(t);q=exp(2i*pi*nu*t);
X=[ones(numel(t),1),real(q),imag(q)];
T=X(:,2:3).*(t/sqrt(mean(t.^2)));
[U,S,~]=svd(X,0);d=diag(S);r=sum(d>1e-11*d(1));
U=U(:,1:r);a=svd(T-U*(U'*T),0);
smin=a(end)/sqrt(numel(t));c1=abs(mean(q));G=(1-abs(mean(q.^2)))/2;
end
