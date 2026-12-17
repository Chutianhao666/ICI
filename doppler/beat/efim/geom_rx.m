function [Y,tau,nu]=geom_rx(c,xy,speed,db,snr,fade,third)
% Track x-axis, reference train location (0,0), one fixed point reflector.
vp=speed/3.6;light=299792458; fc=c.fc; N=256;df=15000;
t=c.t.';d=((0:N-1)'-(N-1)/2)/(N*df);B=[500 40];
bins=1+mod((-72:2:70)',N); u=-2i*pi*((-72:2:70)'*df)*1e-9;
X=exp(1i*pi/2*randi([0 3],c.K,c.M)+1i*pi/4);
e=40*(rand-.5);w=100*(rand-.5);ph=2*pi*rand(1,3);
L=@(x,a) hypot(a(1)-x,a(2));
gap=@(x) L(x,xy)+norm(xy-B)-L(x,B);
tau=gap(0)*1e9/light;
nu=vp*fc/light*(xy(1)/norm(xy)-B(1)/norm(B));
% Ideal removal of direct-path geometric phase and timing, except residual e,w.
R=zeros(N,c.M);R(bins,:)=X.*exp(u*e);
W=exp(1i*ph(1))*ifft(R,[],1);
R(bins,:)=X.*exp(u*(e+gap(vp*t)*1e9/light));
amp=10.^((db+fade*(t/max(abs(t))))/20);
W=W+amp.*ifft(R,[],1).*exp(1i*ph(2)-2i*pi*fc*(gap(vp*(t+d))-gap(0))/light);
if isfinite(third)
   R(bins,:)=X.*exp(u*(e+620+200*1e9*t/fc));
   W=W+10^(third/20)*ifft(R,[],1).*exp(1i*ph(3)-2i*pi*200*(t+d));
end
Q=fft(W.*exp(2i*pi*w*(t+d)),[],1);
Y=Q(bins,:).*conj(X)+sqrt(10^(-snr/10)/2)*(randn(size(X))+1i*randn(size(X)));
end
