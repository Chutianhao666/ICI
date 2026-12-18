function out = pilot_pair(Y,x,fs,fc,lags,gapNs,dnu,halfHz,model)
% Two total frequency offsets from a coherent burst and a signed pilot gap.
% Y: N-by-R samples BEFORE frequency removal and antenna combining.
% x: N-by-1 reference, fs: sample rate in Hz, fc: scalar coarse total CFO.
% lags: two delay estimates in samples relative to the input window.
% gapNs: later minus earlier delay from a related pilot window (ns).
% dnu: later minus earlier total frequency from the pilot window (Hz).
% halfHz: search radius about fc. model: 'periodic' or 'spline'.
% Phase/gains are re-estimated on Y. No oscillator separation is implied.
if nargin<8 || isempty(halfHz),halfHz=350;end
if nargin<9,model='periodic';end
fs=double(fs); x=x(:); N=size(Y,1); n=(0:N-1)';
assert(numel(x)==N && size(Y,2)>0 && N>2 && numel(lags)==2);
assert(isreal(lags) && all(isfinite(lags)) && isreal([fs,fc,gapNs,dnu,halfHz]));
assert(all(isfinite([fs fc gapNs dnu halfHz])) && fs>0 && gapNs>0 && halfHz>0);
assert(all(isfinite(Y(:))) && all(isfinite(x)) && norm(x)>0);
assert(ismember(model,{'periodic','spline'}));
w=2i*pi*(n-floor(N/2))/fs; rot=exp(w*dnu);
X=fft(x); z=-2i*pi*ifftshift((-floor(N/2):ceil(N/2)-1)')/N;
center=mean(lags(:)); D=center+[-1 1]*gapNs*1e-9*fs/2;
scale=sqrt(max(sum(abs(Y).^2,1),eps)); Yn=bsxfun(@rdivide,Y,scale);
% Bounded local search over common timing and early-path frequency.
% Use physical scales in the simple two-variable Nelder-Mead search.
p=fminsearch(@objective,[0 0],optimset('Display','off','TolX',1e-7,...
    'TolFun',1e-13,'MaxIter',250,'MaxFunEvals',500));
[cost,A,Q,R]=objective(p);
if ~isfinite(cost),error('Two-path fit is singular');end
f=fc+100*p(2);
out.totalHz=[f f+dnu];
out.lagsSamples=D+p(1);
out.gains=R\(Q'*bsxfun(@times,Y,exp(-w*f)));
out.cost=cost;
out.nearLimit=abs(p(1))>1.499 || abs(100*p(2))>halfHz-.1;
out.fit=bsxfun(@times,A*out.gains,exp(w*f));
    function [val,A,Q,R]=objective(a)
        if abs(a(1))>1.5 || abs(a(2)*100)>halfHz
            val=Inf;return
        end
        if strcmp(model,'periodic')
            A=ifft(bsxfun(@times,X,exp(z*(D+a(1)))),[],1);
        else
            A=interp1(n,x,bsxfun(@minus,n,D+a(1)),'spline',0);
        end
        A(:,2)=A(:,2).*rot;
        [Q,R]=qr(A,0);
        if rcond(R)<1e-8,val=Inf;return;end
        V=bsxfun(@times,Yn,exp(-w*(fc+100*a(2))));
        val=norm(V-Q*(Q'*V),'fro')^2/size(Y,2);
    end
end
