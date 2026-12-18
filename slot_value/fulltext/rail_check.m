function rail_check(n,ids,file,offset)
% Conditional tests after first-path timing, coarse CFO and UE association.
% TDL/CDL power-delay slices, not a reproduction of either random channel.
% Parameters shared by receivers. No local toolboxes or input data required.
% id columns: km/h, kHz, profile (1=TDL pair,2=TDL5,3=CDL5,4=CDL pair),
% geometry (0=route segment,1=near cancellation), LoS bound (-1=speed only),
% preamble echo (0=absent,1=present,2=independent angle), seed, GHz
cases=[80 15 1 0 50 1 1 2.16
350 15 1 0 -1 1 2 1.97
350 15 1 0 50 1 2 1.97
350 15 1 0 0 1 2 1.97
350 30 1 0 50 1 2 1.97
350 15 2 0 50 1 2 1.97
350 15 3 0 50 1 2 1.97
350 15 4 0 50 1 2 1.97
500 15 1 0 50 1 3 1.97
500 15 1 1 50 1 4 1.97
500 15 1 1 50 0 4 1.97
500 15 1 1 50 2 4 1.97
500 30 1 1 50 1 4 1.97
350 15 1 0 50 0 2 1.97
350 15 1 0 50 2 2 1.97
500 15 2 1 50 1 4 1.97];
if nargin<1,n=1000;end
if nargin<2,ids=1:size(cases,1);end
if nargin<3,file='rail.csv';end
if nargin<4,offset=0;end
fid=fopen(file,'w');assert(fid>0)
fprintf(fid,'id,kmh,scs_kHz,profile,stress,los_bound_Hz,preamble_echo,seed_id,GHz,n,method,ber,ber_minus_pilot7,paired_se,ber_minus_pilot,se_vs_pilot,large_error,abs_error_median_Hz,near_null_fraction,ber_minus_local7,se_vs_local7\n');
for id=ids
 u=cases(id,:);u(7)=u(7)+offset;rng(73000+u(7),'twister');
 df=u(2)*1e3;fd=u(1)/3.6*u(8)*1e9/299792458;
 if u(3)<=2
   delays=[100 200 300 400];db=[-3.14 -17.02 -26.31 -39.35];
 else
   delays=[282.813 70.787 180.345 806.152];db=[-11.4 -23.7 -20.9 -15.1]+.5;
 end
 L=1+3*ismember(u(3),[2 3]);amps=10.^(db/20);
 x=(2*rand(1,n)-1)*(500-496*u(4));los=-fd*x./sqrt(x.^2+50^2+21.8^2);
 losHat=los+u(5)*(2*rand(1,n)-1);
 uv=2*rand(4,n)-1;nu=fd*uv-los;
 if u(4),nu(1,:)=sign(uv(1,:)).*(730+90*abs(uv(1,:)));end
 assert(all(abs(nu(1,:)+los)<=fd+1e-6));
 N=256;cp=18*ones(1,14);cp(1)=18+2*u(2)/15;if df==15e3,cp(8)=20;end
 t=(cumsum(cp+N)-(N+1)/2)/(df*N);t=t-mean(t);
 p=[3 12];half=.5/diff(t(p));data=setdiff(1:14,p);k=(-36:35)';ip=1:2:72;bin=1+mod(k,N);
 [T,K]=meshgrid(t(data),k*df);[tp,kp]=meshgrid(t(p),k(ip)*df);
 T=T(:);K=K(:);tp=tp(:);kp=kp(:);n0=10^-1.5;
 f=100*rand(1,n)-50;h=[1 amps]'.*exp(2i*pi*rand(5,n));
 X=(sign(rand(72,14,n)-.5)+1i*sign(rand(72,14,n)-.5))/sqrt(2);X(2:2:end,p,:)=0;
 tm=(((0:N-1)'-(N-1)/2)/(N*df)+t);
 Y=zeros(size(X));z=zeros(N,14);
 for j=1:n
   z(bin,:)=X(:,:,j);r=ifft(z,[],1).*exp(2i*pi*f(j)*tm)*h(1,j);
   for l=1:L
     z(bin,:)=X(:,:,j).*exp(-2i*pi*df*k*delays(l)*1e-9);
     r=r+ifft(z,[],1).*exp(2i*pi*(f(j)+nu(l,j))*tm)*h(l+1,j);
   end
   v=fft(r,[],1);Y(:,:,j)=v(bin,:);
 end
 Y=Y+sqrt(n0/2)*(randn(size(X))+1i*randn(size(X)));
 R=reshape(Y(ip,p,:).*conj(X(ip,p,:)),[],n);
 received=reshape(Y(:,data,:),[],n);bits=reshape(X(:,data,:),[],n);
 % Preamble: 0 dB SNR per time sample, independent gains and residual.
 Nr=1024;kr=(-419:419)';q=(0:838)';Z=fft(exp(-1i*pi*129*q.*(q+1)/839))/sqrt(839);
 tr=((0:Nr-1)'-(Nr-1)/2)/(Nr*1250);
 fr=100*rand(1,n)-50;hr=[1 amps]'.*exp(2i*pi*rand(5,n));
 alt=fd*(2*rand(4,n)-1)-los;vr=nu;if u(6)==2,vr=alt;end
 make=@(d,freq) atom(kr,Z,Nr,1250,tr,d,freq);
 Rr=make(zeros(1,n),fr).*hr(1,:);
 if u(6)>0
   for l=1:L,Rr=Rr+make(delays(l)*ones(1,n),fr+vr(l,:)).*hr(1+l,:);end
 end
 Rr=Rr+(randn(size(Rr))+1i*randn(size(Rr)))/sqrt(2);
 % Profile over four candidate excess delays and residual CFO for each v.
 V=(-1850:50:1850)';nv=numel(V);[F,D,W]=ndgrid(-50:25:50,delays,V);
 F=F(:).';D=D(:).';W=W(:).';nf=numel(F)/nv;
 [s,a,b,g]=score2(exp(2i*pi*tp*F),exp(2i*pi*(tp*(F+W)-kp*(D*1e-9))),R);
 [sp,idx]=max(reshape(s/n0,nf,nv,n),[],1);sp=reshape(sp,nv,n);
 idx=reshape(idx,nv,n)+nf*(0:nv-1)';
 [sr,ar,~,gr]=score2(make(0*D,F),make(D,F+W),Rr);
 pre=reshape(max(reshape(sr,nf,nv,n),[],1),nv,n);
 % Conditional marginal evidence after projecting out the direct path.
 % The projected echo gain prior has variance 0.25. Include a direct-only
 % model and a model with an independent excess frequency in the preamble.
 direct=Nr*abs(ar).^2;lambda=Nr*.25*(1-abs(gr).^2);
 logp=direct+(sr-direct).*lambda./(1+lambda)-log1p(lambda);
 marginal=reshape(logmean(reshape(logp,nf,nv,n)),nv,n);
 absent=logmean(direct(1:5,:));
 if u(5)<0,allowed=abs(V)<=2*fd+25+zeros(1,n);
 else,allowed=abs(V+losHat)<=fd+u(5)+25;end
 assert(all(min(abs(V-nu(1,:))+1e5*(~allowed),[],1)<=25.00001))
 sp(~allowed)=-Inf;pre(~allowed)=-Inf;marginal(~allowed)=-Inf;
 independent=logmean(marginal)+log(nv./sum(allowed,1));
 anchor=max([absent;independent],[],1);
 floorLog=anchor+log(exp(absent-anchor)+exp(independent-anchor));
 mix=max(marginal,floorLog)+log1p(exp(-abs(marginal-floorLog)));
 assert(all(max(mix-floorLog,[],1)<=log1p(sum(allowed,1))+1e-9));
 [~,hard]=max(pre);[~,joint]=max(sp+pre);[~,soft]=max(sp+mix);
 % Four or seven separated peaks for data validation, no access to true symbols.
 z=sp;ix=zeros(13,n);
 for r=[1:4 8:10]
   [peak,j]=max(z);j(~isfinite(peak))=ix(1,~isfinite(peak));ix(r,:)=j;
   z(abs(V-reshape(V(j),1,n))<250)=-Inf;
 end
 % Replace the three PRACH proposals with the best unused pilot scores.
 z=sp;
 for r=1:4,z(sub2ind(size(z),ix(r,:),1:n))=-Inf;end
 for r=11:13
   [peak,j]=max(z);j(~isfinite(peak))=ix(1,~isfinite(peak));ix(r,:)=j;
   z(sub2ind(size(z),j,1:n))=-Inf;
 end
 ix(5:7,:)=[hard;joint;soft];err=zeros(17,n);metric=zeros(13,n);
 est=zeros(size(err));est(1:13,:)=reshape(V(ix),size(ix));
 for r=1:13
   i=idx(sub2ind(size(idx),ix(r,:),1:n));j=sub2ind(size(a),i,1:n);c=reshape(g(i),1,n);
   y=(b(j)-conj(c).*a(j))./(1-abs(c).^2);x0=a(j)-c.*y;
   H=exp(2i*pi*T*F(i)).*x0+exp(2i*pi*(T*(F(i)+W(i))-K*(D(i)*1e-9))).*y;
   yh=received.*conj(H);dec=(sign(real(yh))+1i*sign(imag(yh)))/sqrt(2);
   metric(r,:)=mean(abs(received-H.*dec).^2,1);
   err(r,:)=mean((real(dec)~=real(bits))+(imag(dec)~=imag(bits)),1)/2;
 end
 lists={1:4,1:7,[1:4 8:10],[1:4 11:13]};
 for r=14:17
   candidates=lists{r-13};[~,j]=min(metric(candidates,:),[],1);j=reshape(candidates(j),1,n);sel=sub2ind(size(err),j,1:n);
   err(r,:)=err(sel);est(r,:)=est(sel);
   for m=1:n,assert(err(r,m)==err(j(m),m) && est(r,m)==est(j(m),m));end
 end
 names={'pilot','','','','hard','joint','mix','','','','','','','data4','data7','pilot7','local7'};
 for r=[1 5:7 14:17]
   d0=err(r,:)-err(1,:);dif=err(r,:)-err(16,:);dl=err(r,:)-err(17,:);ae=abs(est(r,:)-nu(1,:));
   fprintf(fid,'%d,%d,%d,%d,%d,%d,%d,%d,%.2f,%d,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%.6f,%.4f,%.6f,%.9f,%.9f\n',id,u,n,names{r},mean(err(r,:)),mean(dif),std(dif)/sqrt(n),mean(d0),std(d0)/sqrt(n),mean(ae>=half),median(ae),mean(cos(pi*nu(1,:)/(2*half)).^2<.1),mean(dl),std(dl)/sqrt(n));
 end
 fprintf('Case %d complete\n',id)
end
fclose(fid);
end
function y=logmean(x)
c=max(x,[],1);y=c+log(mean(exp(x-c),1));
end
function [s,a,b,g]=score2(A,B,R)
g=mean(conj(A).*B,1).';den=1-abs(g).^2;assert(all(den>1e-7))
a=A'*R/size(A,1);b=B'*R/size(A,1);
s=(abs(a).^2+abs(b-conj(g).*a).^2./den)*size(A,1);
end
function A=atom(k,Z,N,df,t,d,f)
A=zeros(N,numel(d));A(1+mod(k,N),:)=Z.*exp(-2i*pi*k*df*(d*1e-9));
A=ifft(A,[],1)*N/sqrt(numel(k)).*exp(2i*pi*t*f);
end
