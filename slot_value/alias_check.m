function alias_check(file)
% Conditional (known relative delay, aligned first path) discrimination.
% Return the fraction of residual ray energy lost by the wrong alias,
% allowing an independent optimal complex coefficient in either hypothesis.
if nargin==0,file='alias.csv';end
fid=fopen(file,'w');assert(fid>=0)
fprintf(fid,'scs_kHz,locations,gap_ns,offset_Hz,alias_Hz,eta_pilot,eta_prach\n');
for df=[15000 30000]
 N=256;cp=18*ones(1,14);cp(1)=18+2*df/15000;if df==15000,cp(8)=20;end
 t=(cumsum(cp+N)-(N+1)/2)/(N*df);
 dt=t(12)-t(3);v=0.5/dt;
 for p={[2 11],[2 7 11],[2 5 8 11]}
   pos=p{1};[T,K]=meshgrid(t(1+pos),(-36:2:34)*df);
   for d=[50 70 90]
     h=exp(2i*pi*(T(:)*[-v v]-K(:)*[d d]*1e-9));
     eta=loss(ones(numel(T),1),h);
     if numel(pos)==2,assert(abs(eta)<1e-10);else,assert(eta>.05);end
     L=839;k=(-419:419)';x=(0:L-1)';z=zeros(1024,2);
     z(1+mod(k,1024),:)=fft(exp(-1i*pi*129*x.*(x+1)/L)).*exp(-2i*pi*k*1250*[0 d]*1e-9);
     a=ifft(z,[],1);w=((0:1023)'-511.5)/(1250*1024);
     ep=loss(a(:,1),a(:,2).*exp(2i*pi*w*[-v v]));
     assert(ep>.05)
     fprintf(fid,'%d,%d,%d,%.7f,%.7f,%.8g,%.8g\n',df/1000,numel(pos),d,v,2*v,eta,ep)
   end
 end
end
fclose(fid);
end
function e=loss(a,b)
q=b-a*((a'*b)/(a'*a));q=q./sqrt(sum(abs(q).^2,1));
e=max(0,1-abs(q(:,1)'*q(:,2))^2);
end
