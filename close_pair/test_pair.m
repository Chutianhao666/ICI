function test_pair()
addpath(fullfile(fileparts(mfilename('fullpath')),'..','doppler','beat','efim'))
N=4096;fs=5.12e6;k=(-419:419)';bins=1+mod(k,N);
rng(31);X=exp(2i*pi*rand(size(k)));Z=zeros(N,1);Z(bins)=X;
x=ifft(Z)*sqrt(N);D=[3 3+70e-9*fs];F=[920 750];
H=[1 1i; .34i .32];B=exp((-2i*pi/N)*k*D);
w=2i*pi*((0:N-1)'-N/2)/fs;
V=zeros(N,2);V(bins,:)=B.*X;
burst=@(f)(ifft(V,[],1)*sqrt(N).*exp(w*f))*H;
Y=burst(F);
[a,flag]=dynamic_ls(Y,k,fs,D,F,H,0);
assert(~flag && norm(a-X)/norm(X)<1e-6)
[b,flag]=dynamic_ls(burst([920 920]),k,fs,D,[920 920],H,.2);
s=sum(abs(B*H).^2,2);
assert(~flag && norm(b-X.*s./(s+.2))/norm(X)<1e-6)
c=bridge_model([0 1 4 6]);p=exp(2i*pi*rand(1,c.M));
pilot=(1+.34i*exp(c.u*70)*exp(-2i*pi*170*c.t.')).*p;
z=reopen_pair(Y,x,fs,910,3.1,pilot,1e-4,12);
assert(z.accept && max(abs(z.paths.totalHz-F))<.1 && max(abs(z.paths.lagsSamples-D))<.001)
z=reopen_pair(Y,x,fs,910,3.1,ones(c.K,1)*p,1e-4,12);
assert(~z.accept);disp('test_pair passed')
end
