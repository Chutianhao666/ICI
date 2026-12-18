function check_frequency_interval()
% Independent example: minimizing a common-frequency waveform residual need
% not produce a convex average of two physical offsets. No proprietary data.
N=4096;fs=5.12e6; t=((0:N-1)'-N/2)/fs;
k=(-419:419)';D=[3 3+280e-9*fs];u=(0:numel(k)-1)';
X=fft(cos(pi*u.*(u+1)/numel(k)));
S=zeros(N,2);S(1+mod(k,N),:)=X.*exp(-2i*pi*k*D/N);
S=ifft(S,[],1);[Q,~]=qr(S,0);
f=[1000 900];r=10^(-8.7/20);
blend=(f(1)+r^2*f(2))/(1+r^2);
for phase=[0 pi]
    y=(S.*exp(2i*pi*t*f))*[1;r*exp(1i*phase)];
    % For every candidate, optimize both complex gains, keeping delays exact.
    residual=@(v) loss(v,t,y,Q);
    grid=800:1:1200;
    [~,i]=min(arrayfun(residual,grid));
    best=fminbnd(residual,grid(i)-1,grid(i)+1);
    fprintf('Phase %.0f deg: power mean %.3f Hz; common fit %.3f Hz\n',...
        phase*180/pi,blend,best);
    if phase==0
        assert(best>min(f) && best<max(f))
    else
        assert(best>max(f) && residual(best)<residual(max(f)))
    end
end
end
function J=loss(v,t,y,Q)
z=y.*exp(-2i*pi*t*v);
J=norm(z-Q*(Q'*z))^2/norm(y)^2;
end
