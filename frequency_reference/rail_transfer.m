function rail_transfer(id,n,folder)
% Two-ray motion from a saved burst (time 0) to a later pilot window.
% No first-paper receiver or private inputs are needed for this part.
if nargin<2,n=160;end
if nargin<3,folder=pwd;end
addpath(fullfile(fileparts(mfilename('fullpath')),'..','doppler','beat','efim'))
c=bridge_model([0 1 4 6]);h=general_model(c);
% Excess delay (ns), reflected power (dB), relative frequency at burst (Hz).
sets=[280 -8.7 -100;280 3 -100;280 -8.7 -1000;100 -8.7 -1000;280 -8.7 0];
gap=sets(id,1);db=sets(id,2);nu=sets(id,3);
B=c.bs; C=c.light; fc=c.fc; v=c.speed;
P=from_pair(B,c.fd,gap*1e-9*C,nu,-1);
fid=fopen(fullfile(folder,sprintf('pilots%d.csv',id)),'w');assert(fid>0)
fprintf(fid,'id,trial,ms,gap0,nu0,db,bx,by,phase11,phase12,phase21,phase22,timing,osc,gap1,nu1,ghat,nhat,gback,nback,nflip,valid\n');
for ms=[3 10 30 60]
 t0=ms/1000; t=t0+c.t.'; Bt=B-[v*t0 0 0];
 dist=@(x,A) sqrt((A(1)-v*x).^2+A(2)^2+A(3)^2);
 excess=@(x) dist(x,P)+norm(P-B)-dist(x,B);
 gt=excess(t0)*1e9/C;
 nt=c.fd*((P(1)-v*t0)/dist(t0,P)-(B(1)-v*t0)/dist(t0,B));
 assert(norm(P-from_pair(Bt,c.fd,gt*1e-9*C,nt,-1)-[v*t0 0 0])<1e-5)
 N=c.N;tt=t+((0:N-1)'-(N-1)/2)/(N*c.df);
 a=excess(t)*1e9/C; p=exp(-2i*pi*fc*(excess(tt)-excess(0))/C);
 bins=1+mod((-36:2:34)',N);fu=-2i*pi*(-36:2:34)'*c.df*1e-9;
 rng(81203+id,'twister')
 for j=1:n
  phase=2*pi*rand(1,4); timing=2+2*rand; osc=600*rand-300;
  X=exp(1i*pi/4+1i*pi/2*randi([0 3],c.K,c.M));
  e=40*(rand-.5);rot=exp(2i*pi*rand(1,c.M)+2i*pi*(100*rand-50)*(tt-t0));
  Z=zeros(N,c.M);Z(bins,:)=X.*exp(fu*e);
  W=ifft(Z,[],1)*exp(1i*phase(1));
  Z(bins,:)=X.*exp(fu*(a+e));
  W=W+10^(db/20)*exp(1i*phase(3))*ifft(Z,[],1).*p;
  Y=fft(W.*rot,[],1);Y=Y(bins,:).*conj(X)+sqrt(10^(-1.5)/2)*(randn(size(X))+1i*randn(size(X)));
  [tau,b,ee]=general_score(h,Y,10^(-1.5));q=refine_cpe(c,Y,[ee;tau;b],false,2001);
  valid=abs(q(3)/c.fd+Bt(1)/norm(Bt))<=1;
  for side=[1 -1]
   Q=from_pair(Bt,c.fd,q(2)*1e-9*C,q(3),side)+[v*t0 0 0];
   nb=c.fd*Q(1)/norm(Q)-c.losHz;
   gb=(norm(Q)+norm(Q-B)-norm(B))*1e9/C;
   if side==1,nflip=nb;end
  end
  row=[id j ms gap nu db P(1:2) phase timing osc gt nt q(2:3).' gb nb nflip valid];
  fprintf(fid,[repmat('%.14g,',1,numel(row)-1) '%.14g\n'],row);
 end
 fprintf('set %d, %.0f ms: %.3f ns, %.3f Hz\n',id,ms,gt,nt);
end
fclose(fid);
end
function S=from_pair(B,fd,de,nu,side)
% Project nonphysical measured direction cosines onto [-1,1] and flag outside.
u=max(-1,min(1,nu/fd+B(1)/norm(B)));
dir=[u side*sqrt(1-u^2) 0];L=norm(B)+de;
S=dir*(L^2-dot(B,B))/(2*(L-dir*B.'));
end
