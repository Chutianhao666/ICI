function out=two_start_pair(Y,x,fs,fc,lags,gapNs,dnu,halfHz)
% Two initial centers: retained delay midpoint and a constrained fresh scan.
% This version models periodic references only. The decision uses data fit.
if nargin<8,halfHz=350;end
fs=double(fs);N=size(Y,1);p=gapNs*1e-9*fs;
assert(p>0 && p<=8,'The relative delay must fit the 0 to 8 sample window.')
left=pilot_pair(Y,x,fs,fc,lags,gapNs,dnu,halfHz,'periodic');
w=2i*pi*((0:N-1)'-floor(N/2))/fs;
z=-2i*pi*ifftshift((-floor(N/2):ceil(N/2)-1)')/N;X=fft(x(:));
Z=bsxfun(@rdivide,Y,sqrt(max(sum(abs(Y).^2,1),eps)));
Z=bsxfun(@times,Z,exp(-fc*w));
best=inf;pair=[];
for d=0:.25:(8-p+1e-10)
    D=d+[0 p];
    S=ifft(bsxfun(@times,X,exp(z*D)),[],1);
    S(:,2)=S(:,2).*exp(w*dnu);
    [Q,R]=qr(S,0);
    if rcond(R)<1e-8,continue;end
    val=norm(Z-Q*(Q'*Z),'fro')^2;
    if val<best,best=val;pair=D;end
end
assert(~isempty(pair))
right=pilot_pair(Y,x,fs,fc,pair,gapNs,dnu,halfHz,'periodic');
if right.cost<left.cost
    out=right;out.start='scan';
else
    out=left;out.start='retained';
end
out.costs=[left.cost right.cost];
end
