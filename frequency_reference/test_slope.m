function test_slope()
% Check the projected derivative against a local noiseless two-sided fit.
N=512;f=640e3;t=((0:N-1)'-N/2)/f;
rng(912,'twister')
X=zeros(N,1);X(mod(-110:110,N)+1)=exp(2i*pi*rand(221,1));
z=-2i*pi*ifftshift((-N/2:N/2-1)')/N;
S=ifft(X.*exp(z*[3.2 4.1]),[],1);St=ifft(fft(S).*z,[],1);
w=2i*pi*t;
for p=[.35 1.4]
 H=[1 1i;p*exp(1.1i) -p];
 P=sum(abs(S*H).^2);
 beta=common_slope(S,St,H,t,P);
 for k=1:2
  Y=(S.*exp(w*[0 (-1)^k]))*H;
  J=@(v) loss(v,Y,S,z,w,P);
  v=fminsearch(J,[0 0],optimset('TolX',1e-11,'TolFun',1e-18,'MaxIter',500));
  result(k)=v(2);
 end
 assert(abs(diff(result)/2-beta)<1e-4)
 fprintf('Theory %.7f, numerical %.7f\n',beta,diff(result)/2)
end
end
function v=loss(x,Y,S,z,w,p)
D=ifft(fft(S).*exp(z*x(1)),[],1).*exp(w*x(2));
v=sum(sum(abs(Y-D*(D\Y)).^2)./p);
end
