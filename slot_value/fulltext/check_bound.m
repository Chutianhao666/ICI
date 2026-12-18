function check_bound()
% Verify the normalized matched-filter formula, complex Gaussian integral,
% and the finite-list upper bound against independent implementations.
rng(221,'twister');N=32;rho=.25;mx=zeros(1,3);rat=0;
for q=1:1000
 A=exp(2i*pi*rand(N,1));B=A.*exp(2i*pi*rand(N,1)*(.01+.99*rand));
 R=randn(N,1)+1i*randn(N,1);g=A'*B/N;a=A'*R/N;b=B'*R/N;
 S0=N*abs(a)^2;S=S0+N*abs(b-conj(g)*a)^2/(1-abs(g)^2);
 X=[A B];sqr=norm(X*(X\R))^2;
 lambda=N*rho*(1-abs(g)^2);
 lr=(S-S0)*lambda/(1+lambda)-log1p(lambda);
 U=null(A');C=eye(N-1)+rho*(U'*B)*(B'*U);y=U'*R;
 lr2=real(y'*y-y'*(C\y))-2*sum(log(diag(chol(C))));
 m=randi([2 75]);L=exp(30*randn(m,1));L0=exp(30*randn);
 add=log1p(L/(L0+mean(L)));sp=10*randn(m,1);
 [~,j]=max(sp+add);reg=max(sp)-sp(j);
 mx=max(mx,[abs(S-sqr) abs(lr-lr2) max(add)-log(1+m)]);
 rat=max(rat,reg/log(1+m));assert(reg<=log(1+m)+1e-12)
end
assert(max(mx)<1e-8)
fprintf('max score error %.4g, log evidence error %.4g, excess %.4g, worst loss/bound %.6f\n',mx,rat)
end
