function [X,flag]=dynamic_ls(Y,k,fs,D,F,H,lambda)
% Regularized inverse with a different phase ramp for each path.
% Y: raw N x R samples, k: active signed DFT bins, D: samples, F: Hz,
% H: path x antenna complex gains at floor(N/2) (zero-based). X unitary DFT.
N=size(Y,1); k=k(:); D=D(:).'; F=F(:).'; bins=1+mod(k,N);
assert(numel(D)==numel(F) && isequal(size(H),[numel(D),size(Y,2)]))
assert(lambda>=0 && numel(unique(bins))==numel(k) && all(k==round(k)))
B=exp((-2i*pi/N)*k*D); W=exp((2i*pi/fs)*((0:N-1)'-floor(N/2))*F);
[X,flag]=pcg(@normal,adj(Y),1e-7,80);
    function b=adj(y)
        Z=fft((y*H').*conj(W),[],1)/sqrt(N);
        b=sum(conj(B).*Z(bins,:),2);
    end
    function b=normal(a)
        Z=zeros(N,numel(D));Z(bins,:)=B.*a;
        b=adj((ifft(Z,[],1)*sqrt(N).*W)*H)+lambda*a;
    end
end
