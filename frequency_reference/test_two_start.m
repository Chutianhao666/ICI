function test_two_start()
% The first center is deliberately wrong by more than the local radius.
rng(891);N=4096;fs=5.12e6;
w=2i*pi*((0:N-1)'-N/2)/fs;z=-2i*pi*ifftshift((-N/2:N/2-1)')/N;
X=zeros(N,1);X(mod(-419:419,N)+1)=exp(2i*pi*rand(839,1));
for dg=[100 280]
 D=3.15+[0 dg*1e-9*fs];
 f=[955 -45];Y=(ifft(X.*exp(z*D),[],1).*exp(w*f))*[1 1i;.35i .35];
 r=two_start_pair(Y,ifft(X),fs,1024,[6 7.9],dg,diff(f),350);
 assert(max(abs(r.totalHz-f))<.02 && strcmp(r.start,'scan'))
end
disp('Both incorrect-center tests passed.')
end
