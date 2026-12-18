function test_pilot_pair()
% No archive, toolbox, or train data required.
rng(735,'twister');N=1024;fs=1.28e6;n=(0:N-1)';w=2i*pi*(n-N/2)/fs;
X=zeros(N,1);X(1+mod(-270:270,N))=exp(2i*pi*rand(541,1));x=ifft(X);
z=-2i*pi*ifftshift((-N/2:N/2-1)')/N;
for model={'periodic','spline'}
 for dnu=[-100 0 100]
   D=[2.4 3.1];f=916;
   if strcmp(model{1},'periodic')
     A=ifft(bsxfun(@times,X,exp(z*D)),[],1);
   else
     A=interp1(n,x,bsxfun(@minus,n,D),'spline',0);
   end
   Y=(A.*exp(w*[f f+dnu]))*[1 1i;1.5i 1.2];
   res=pilot_pair(Y,x,fs,f-95,fliplr(D+.1),diff(D)*1e9/fs,dnu,350,model{1});
   assert(max(abs(res.totalHz-[f f+dnu]))<.002)
   assert(max(abs(res.lagsSamples-D))<1e-5)
   assert(norm(res.fit-Y,'fro')/norm(Y,'fro')<1e-5)
 end
end
disp('Six noise-free two-path checks passed.')
end
