function [Y,D,xy,leak,iciN]=matched_rx(c,gap_ns,absnu,echo,snr,extra_ns,extra_db,drift_db)
% Echo bearing chosen so that centre excess delay and differential Doppler
% match prescribed targets. Each trial pairs raw FFT with its diagonal part.
if nargin<8,drift_db=0;end
if nargin<6,extra_ns=620;extra_db=-inf;end
v=350/3.6;light=299792458; fc=c.fc; N=256;df=15000;
t=c.t.';d=((0:N-1)'-(N-1)/2)/(N*df);B=[500 40]; L0=norm(B);
cs=B(1)/L0-absnu*light/(v*fc);assert(abs(cs)<=1);
u=[cs sqrt(1-cs^2)];l=L0+light*gap_ns*1e-9;
r=(l^2-L0^2)/(2*(l-u*B.'));xy=r*u;
assert(abs(r+norm(B-xy)-l)<1e-8)
bins=1+mod((-72:2:70)',N);fu=-2i*pi*((-72:2:70)'*df)*1e-9;
X=exp(1i*pi/2*randi([0 3],c.K,c.M)+1i*pi/4);
e=40*(rand-.5);w=100*(rand-.5);ph=2*pi*rand(1,3);
L=@(x,a) hypot(a(1)-x,a(2));
gap=@(x) L(x,xy)+norm(xy-B)-L(x,B);
R=zeros(N,c.M);R(bins,:)=X.*exp(fu*e);
rot0=exp(1i*ph(1)+2i*pi*w*(t+d));
W=ifft(R,[],1).*rot0;
base=R(bins,:).*mean(rot0,1);
R(bins,:)=X.*exp(fu*(e+gap(v*t)*1e9/light));
rot1=exp(1i*ph(2)-2i*pi*fc*(gap(v*(t+d))-gap(0))/light+2i*pi*w*(t+d));
leak=1-mean(abs(mean(rot1,1)).^2);
% dB slope across the seven-slot observation, fixed magnitude at the centre.
amp=10.^((echo+drift_db*t/(max(t)-min(t)))/20);
W=W+amp.*ifft(R,[],1).*rot1;
base=base+amp.*R(bins,:).*mean(rot1,1);
if isfinite(extra_db)
   R(bins,:)=X.*exp(fu*(e+extra_ns+200*1e9*t/fc));
   rot2=10^(extra_db/20)*exp(1i*ph(3)+2i*pi*(w-200)*(t+d));
   W=W+ifft(R,[],1).*rot2;
   base=base+R(bins,:).*mean(rot2,1);
end
Q=fft(W,[],1); noise=sqrt(10^(-snr/10)/2)*(randn(size(X))+1i*randn(size(X)));
Y=Q(bins,:).*conj(X)+noise;D=base.*conj(X)+noise;
iciN=mean(abs(Y(:)-D(:)).^2)*10^(snr/10);
end
