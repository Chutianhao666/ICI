function slot_value(n,folder,ids,file)
% Single-slot CP-OFDM study. Run from this directory in MATLAB or Octave.
if nargin<1,n=600;end
if nargin<2,folder=pwd;end
% SCS kHz, pilot count, min/max abs differential Hz, echo dB, SNR dB.
% Appended columns: bits/symbol, PRACH SNR per sample (first path), difference drift Hz,
% residual timing error bound ns, delay range ns, ZC root.
cases=[15 2 130 200 -8.7 20;15 2 500 700 -8.7 20;15 2 900 1200 -8.7 20;...
 15 2 900 1200 -3 20;15 3 900 1200 -3 20;15 4 900 1200 -3 20;...
 30 2 900 1200 -3 20;15 2 900 1200 -3 10;15 2 900 1200 -3 25;...
 15 2 0 0 -3 20;15 2 500 700 -3 20;15 2 130 200 -3 20];
cases=[cases repmat([4 5 0 0 50 90 129],size(cases,1),1)];
cases=[cases;15 2 900 1200 -3 15 2 5 0 0 50 90 129;...
 15 2 900 1200 -3 10 2 5 0 0 50 90 129;...
 15 2 900 1200 -3 20 4 -5 0 0 50 90 129;...
 15 2 900 1200 -3 20 4 -10 0 0 50 90 129;...
 15 2 900 1200 -3 20 4 5 50 0 50 90 129;...
 15 2 900 1200 -3 20 4 5 0 30 50 90 129;...
 15 2 900 1200 -3 20 4 5 0 0 50 90 1;...
 15 2 900 1200 -3 20 4 5 0 0 100 180 129;...
 15 2 500 1200 -3 15 2 0 30 15 50 90 129;...
 15 2 500 1200 -8.7 15 2 0 30 15 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -8.7 15 2 0 0 0 50 90 129;...
 15 3 650 900 -3 15 2 0 0 0 50 90 129;...
 30 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 30 15 50 90 129;...
 15 2 650 900 -3 15 2 -10 30 15 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 1;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 30 60 50 90 129;...
 15 2 650 900 -3 15 2 0 30 120 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 250 500 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 30 2 1450 1700 -3 15 2 0 0 0 50 90 129;...
 30 2 1450 1700 -8.7 15 2 0 0 0 50 90 129;...
 30 2 1450 1700 -3 15 2 0 30 15 50 90 129;...
 15 4 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 -10 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129;...
 15 2 650 900 -3 15 2 0 0 0 50 90 129];
if nargin<3,ids=1:size(cases,1);end
if nargin<4,file='slot.csv';end
fid=fopen(fullfile(folder,file),'w');assert(fid>0)
fprintf(fid,'id,scs_kHz,pilots,lo_Hz,hi_Hz,echo_dB,snr_dB,qbits,pre_snr,drift,t_err,gap_lo,gap_hi,root,n,method,nmse_dB,ber,bits,delta_ber_vs_joint,paired_se,delay20,freq25,large_error\n');
for id=ids
 rng(490300+id,'twister');u=cases(id,:);M=u(2);df=u(1)*1000;rho=10^(u(5)/10);n0=10^(-u(6)/10);
 N=256;cp=18*ones(1,14);cp(1)=18+2*u(1)/15;if df==15e3,cp(8)=20;end
 t=(cumsum(cp+N)-(N+1)/2)/(df*N);t=t-mean(t);
 assert(sum(cp+N)==N*df*.001*15/u(1))
 if M==2,p=[2 11]+1;elseif M==3,p=[2 7 11]+1;else,p=[2 5 8 11]+1;end
 data=setdiff(1:14,p);k=(-36:35)';ip=1:2:72;bin=1+mod(k,N);
 [T,K]=meshgrid(t(data),k*df);[tp,kp]=meshgrid(t(p),k(ip)*df);
 T=T(:);K=K(:);tp=tp(:);kp=kp(:);
 f=100*rand(1,n)-50;if id==38,f=f*4;end;nu=sign(rand(1,n)-.5).*(u(3)+diff(u(3:4))*rand(1,n));
 tau=u(11)+(u(12)-u(11))*rand(1,n);te=u(10)*(2*rand(1,n)-1);a=exp(2i*pi*rand(1,n));b=sqrt(rho)*exp(2i*pi*rand(1,n));
 % Timing locked to first ray. CP-contained circular shifts, within-symbol Doppler.
 const=[-3 -1 3 1]/sqrt(10);br=randi(4,72,14,n);bi=randi(4,72,14,n);
 if u(7)==2
   X=(sign(br-2.5)+1i*sign(bi-2.5))/sqrt(2);
 else
   X=const(br)+1i*const(bi);
 end
 X(:,p,:)=0;
 X(ip,p,:)=exp(1i*pi/4+1i*pi/2*randi([0 3],36,M,n));
 Y=zeros(size(X));tm=(((0:N-1)'-(N-1)/2)/(N*df)+t);
 for j=1:n
   z=zeros(N,14);z(bin,:)=X(:,:,j).*exp(-2i*pi*df*k*te(j)*1e-9);
   r=ifft(z,[],1).*exp(2i*pi*f(j)*tm)*a(j);
   z(bin,:)=X(:,:,j).*exp(-2i*pi*df*k*(tau(j)+te(j))*1e-9);
   r=r+ifft(z,[],1).*exp(2i*pi*(f(j)+nu(j))*tm)*b(j);
   v=fft(r,[],1);Y(:,:,j)=v(bin,:);
 end
 Y=Y+sqrt(n0/2)*(randn(size(X))+1i*randn(size(X)));
 Z=Y(ip,p,:).*conj(X(ip,p,:));R=reshape(Z,[],n);received=reshape(Y(:,data,:),[],n);
 % Exact channel diagonal includes mean phase ramp over a useful symbol.
 atten=@(x) real(mean(exp((2i*pi*((0:N-1)'-(N-1)/2)/(N*df))*x),1));
 H=exp(2i*pi*T*f).*(a.*atten(f))+exp(2i*pi*(T*(f+nu)-K*(tau*1e-9))).*(b.*atten(f+nu));
 H=H.*exp(-2i*pi*K*(te*1e-9));
 % Frequency-smoothed LS and linear interpolation/extrapolation.
 U=[ones(72,1) k/36 (k/36).^2];V=U*pinv(U(ip,:));
 L=interp1(t(p),eye(M),t(data),'linear','extrap');
 lin=kron(L,V)*R;
 % LMMSE covariances for broad and actual distributions. CPE coherent within slot.
 fit=@(lo,hi) covar(T,K,tp,kp,lo,hi,rho,u)*((covar(tp,kp,tp,kp,lo,hi,rho,u)+n0*eye(numel(tp)))\R);
 wide=fit(0,2000);matched=fit(u(3),u(4));
 rp=rho;
 if id==44,rp=0;end % disappearance of the echo in the preamble
 if id==45,rp=10^(-15/10);end % weaker echo in the preamble
 if id==46,rp=10^(3/10);end
 [pv,v0,side]=preamble(u,n,tau,nu,rp,0.5/(t(p(end))-t(p(1))));
 if ismember(id,[33,34,35,36])
     % Sensitivity to wrong PRACH-PUSCH association (random independent replacement).
     rates=[.01 .05 .10 .25];ii=randperm(n,round(rates(id-32)*n));jj=1+mod(ii-1+randi(n-1,size(ii)),n);
     pv(:,ii)=pv(:,jj);v0(ii)=v0(jj);side(ii)=side(jj);
 end
 if id==30,pv=pv(:,[2:n 1]);v0=v0([2:n 1]);side=side([2:n 1]);end % unrelated preamble
 [est,dd,vv]=gridfit(tp,kp,T,K,R,pv,v0,n0,u,sign(nu));
 % Select between the best nonnegative and negative Doppler fits using
 % unlabeled payload constellation distances. Same REs, no true data bits.
 loss=zeros(2,n);
 for m=7:8
   Q=received./est{m};
   if u(7)==2,dec=(sign(real(Q))+1i*sign(imag(Q)))/sqrt(2);
   else
      cut=@(x) sign(x).*(1+2*(abs(x)>2/sqrt(10)))/sqrt(10);
      dec=cut(real(Q))+1i*cut(imag(Q));
   end
   loss(m-6,:)=sum(abs(received-est{m}.*dec).^2,1);
 end
 % One sign bit extracted by two preamble correlations.
 neg=side<0; hs=est{7}; hs(:,neg)=est{8}(:,neg);
 ds=dd{7};ds(neg)=dd{8}(neg);vs=vv{7};vs(neg)=vv{8}(neg);
 take=loss(2,:)<loss(1,:);
 est{7}(:,take)=est{8}(:,take);dd{7}(take)=dd{8}(take);vv{7}(take)=vv{8}(take);
 est{8}=hs;dd{8}=ds;vv{8}=vs;
 % Separate nuisance phases/gains and CFO per block. No phase stitching.
 methods={'linear','wide','matched','pair','band','plug','joint','band_sign','sign','payload','bit','true_diagonal'};
 E=[{lin,wide,matched},est,{H}];err=zeros(numel(E),n);nm=zeros(numel(E),1);
 for m=1:numel(E)
    nm(m)=sum(abs(E{m}(:)-H(:)).^2)/sum(abs(H(:)).^2);
    Q=received./E{m};
    if u(7)==2
        err(m,:)=mean((xor(real(Q)>0,reshape(br(:,data,:),[],n)>2)+xor(imag(Q)>0,reshape(bi(:,data,:),[],n)>2))/2,1);
    else
        err(m,:)=(biterr2(real(Q),reshape(br(:,data,:),[],n))+biterr2(imag(Q),reshape(bi(:,data,:),[],n)))/(4*size(T,1));
    end
 end
 assert(all(isfinite(err(:))) && all(err(:)>=0 & err(:)<=1))
 fprintf('case %d ',id);fprintf('%.5g ',mean(err,2));fprintf('\n')
 for m=1:numel(E)
   de=err(m,:)-err(7,:);d20=NaN;v25=NaN;bad=NaN;
   if m>=4 && m<=11,d20=mean(abs(dd{m-3}-tau)<=20);v25=mean(abs(vv{m-3}-nu)<=25);bad=mean(abs(vv{m-3}-nu)>700);end
   fprintf(fid,'%d,%d,%d,%d,%d,%.2f,%d,%d,%d,%d,%d,%d,%d,%d,%d,%s,%.7g,%.9g,%d,%.9g,%.9g,%.6g,%.6g,%.6g\n',id,u,n,methods{m},10*log10(nm(m)),mean(err(m,:)),n*u(7)*numel(T),mean(de),std(de)/sqrt(n),d20,v25,bad);
 end
end
fclose(fid);
end
function v=biterr2(x,i)
% Binary labels 00,01,11,10 in order -3,-1,+1,+3.
v=sum(xor(x>0,i>2)+xor(abs(x)<2/sqrt(10),mod(i,2)==0),1);
end
function c=covar(t,k,s,g,lo,hi,rho,u)
dt=t-s.';dk=k-g.';
c=sn(2*u(10)*1e-9*dk).*sn(100*dt).*(1+rho*sn((hi-lo)*dt).*cos(pi*(hi+lo)*dt).*exp(-2i*pi*mean(u(11:12))*1e-9*dk).*sn(diff(u(11:12))*1e-9*dk));
end
function y=sn(x)
y=ones(size(x));q=x~=0;y(q)=sin(pi*x(q))./(pi*x(q));
end
function [F,D,V]=bank()
[F,D,V]=ndgrid(-50:25:50,50:20:90,-2000:50:2000);
F=F(:).';D=D(:).';V=V(:).';
end
function [s,a,b,g]=score2(A,B,R)
g=mean(conj(A).*B,1).';den=1-abs(g).^2;assert(all(den>1e-7))
a=A'*R/size(A,1);b=B'*R/size(A,1);
s=(abs(a).^2+abs(b-conj(g).*a).^2./den)*size(A,1);
end
function [pv,v0,side]=preamble(u,n,tau,nu,rho,half)
% Single ZC root, format-0 useful part. Timing and coarse CFO externally aligned.
% Template has unit mean time-domain power. Independent unknown complex gains.
N=1024;L=839;df=1250;k=(-419:419)';x=(0:L-1)';
Z=fft(exp(-1i*pi*u(13)*x.*(x+1)/L))/sqrt(L);t=((0:N-1)'-(N-1)/2)/(N*df);
n0=10^(-u(8)/10);f=100*rand(1,n)-50;drift=u(9)*(2*rand(1,n)-1);te=u(10)*(2*rand(1,n)-1);
R=atom(k,Z,N,df,t,te,f).*exp(2i*pi*rand(1,n))+...
 atom(k,Z,N,df,t,te+tau,f+nu+drift).*(sqrt(rho)*exp(2i*pi*rand(1,n)));
R=R+sqrt(n0/2)*(randn(size(R))+1i*randn(size(R)));
a=atom(k,Z,N,df,t,0,0);
B=atom(k,Z,N,df,t,[70 70],[-half half]);
B=B-a*((a'*B)/N);B=B./sqrt(sum(abs(B).^2,1));
[~,ix]=max(abs(B'*R).^2,[],1);side=2*ix-3;
[F,D,V]=bank();
s=score2(atom(k,Z,N,df,t,0*D,F),atom(k,Z,N,df,t,D,F+V),R)/n0;
pv=reshape(max(reshape(s,15,81,n),[],1),81,n);
pv=pv-max(pv,[],1);[~,i]=max(pv,[],1);v0=(i-41)*50;
end
function A=atom(k,Z,N,df,t,d,f)
A=zeros(N,numel(d));A(1+mod(k,N),:)=Z.*exp(-2i*pi*k*df*(d*1e-9));
A=ifft(A,[],1)*N/sqrt(numel(k)).*exp(2i*pi*t*f);
end
function [H,dd,vv]=gridfit(t,k,T,K,R,pv,v0,n0,u,sgn)
[f,d,v]=bank();
A=exp(2i*pi*t*f);B=exp(2i*pi*(t*(f+v)-k*(d*1e-9)));
[s,a,b,g]=score2(A,B,R);s=s/n0;
for m=1:8
 score=s;
 if m==5 || m==6,score(sign(v).'~=sgn)=-Inf;end
 if m==2 || m==5,score(abs(v)<u(3) | abs(v)>u(4),:)=-Inf;end
 if m==7,score(v<0,:)=-Inf;end
 if m==8,score(v>=0,:)=-Inf;end
 if m==3,score(v.'~=v0)=-Inf;end
 if m==4,score=s+pv(41+v/50,:);end
 [~,i]=max(score,[],1);j=sub2ind(size(a),i,1:numel(i));q=reshape(g(i),1,[]);
 y=(b(j)-conj(q).*a(j))./(1-abs(q).^2);x=a(j)-q.*y;
 F=f(i);dd{m}=d(i);vv{m}=v(i);
 H{m}=exp(2i*pi*T*F).*x+exp(2i*pi*(T*(F+vv{m})-K*(dd{m}*1e-9))).*y;
end
end
