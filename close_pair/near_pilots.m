function near_pilots(id,n,folder)
% Moving two-ray geometry, one DM-RS branch. No use of a preamble decision.
% ID 1,2 are independent single-path calibration and test sets.
if nargin<2,n=200;end
if nargin<3,folder=pwd;end
addpath(fullfile(fileparts(mfilename('fullpath')),'..','doppler','beat','efim'))
c=bridge_model([0 1 4 6]);h=general_model(c);
% gap range ns, differential frequency magnitude range Hz, echo dB, pilot SNR
sets=[100 100 0 0 -Inf 15;100 100 0 0 -Inf 15;...
 80 110 0 0 -8.7 15;80 110 80 120 -8.7 15;80 110 250 350 -8.7 15;...
 80 110 550 650 -8.7 15;80 110 250 350 3 15;...
 260 300 80 120 -8.7 15;40 60 250 350 -8.7 15;...
 80 110 250 350 -8.7 5;100 100 300 300 -8.7 15;...
 100 100 0 0 -Inf 5;100 100 0 0 -Inf 5;...
 50 90 130 200 -8.7 15;50 90 130 200 -8.7 5];
u=sets(id,:);db=u(5);n0=10^(-u(6)/10);
B=c.bs; C=c.light; fc=c.fc; v=c.speed;
fid=fopen(fullfile(folder,sprintf('near%d.csv',id)),'w');assert(fid>0)
fprintf(fid,'id,trial,gap0,nu0,db,pilot_snr,bx,by,phase11,phase12,phase21,phase22,timing,osc,gap1,nu1,ghat,nhat,test_stat,iterations\n');
t0=.003;t=t0+c.t.'; N=c.N;tt=t+((0:N-1)'-(N-1)/2)/(N*c.df);
bins=1+mod((-36:2:34)',N);fu=-2i*pi*(-36:2:34)'*c.df*1e-9;
rng(681010+id,'twister')
for j=1:n
 gap=u(1)+(u(2)-u(1))*rand;nu=-(u(3)+(u(4)-u(3))*rand);
 ux=(nu+c.losHz)/c.fd;
 dir=[ux -sqrt(1-ux^2) 0];L=c.los+C*gap*1e-9;
 P=dir*(L^2-c.los^2)/(2*(L-dir*B.'));
 dist=@(x,A) sqrt((A(1)-v*x).^2+A(2)^2+A(3)^2);
 excess=@(x) dist(x,P)+norm(P-B)-dist(x,B);
 gt=excess(t0)*1e9/C;
 nt=c.fd*((P(1)-v*t0)/dist(t0,P)-(B(1)-v*t0)/dist(t0,B));
 a=excess(t)*1e9/C; p=exp(-2i*pi*fc*(excess(tt)-excess(0))/C);
 phase=2*pi*rand(1,4); timing=2+2*rand; osc=600*rand-300;
 X=exp(1i*pi/4+1i*pi/2*randi([0 3],c.K,c.M));
 e=40*(rand-.5);rot=exp(2i*pi*rand(1,c.M)+2i*pi*(100*rand-50)*(tt-t0));
 Z=zeros(N,c.M);Z(bins,:)=X.*exp(fu*e);
 W=ifft(Z,[],1)*exp(1i*phase(1));
 Z(bins,:)=X.*exp(fu*(a+e));
 W=W+10^(db/20)*exp(1i*phase(3))*ifft(Z,[],1).*p;
 Y=fft(W.*rot,[],1);Y=Y(bins,:).*conj(X)+sqrt(n0/2)*(randn(size(X))+1i*randn(size(X)));
 [q,it,score]=pilot_evidence(c,h,Y,n0);
 row=[id j gap nu db u(6) P(1:2) phase timing osc gt nt q(2:3).' score it];
 fprintf(fid,[repmat('%.14g,',1,numel(row)-1) '%.14g\n'],row);
end
fclose(fid);
end
