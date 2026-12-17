function blind_sweep(n,cal)
if nargin<1,n=300;end
if nargin<2,cal=3000;end
p=fileparts(mfilename('fullpath'));c=beat_model(4,10,10,1400);h=product_setup(c);
f=fopen(fullfile(p,'geometry.csv'),'w');assert(f>0);
fprintf(f,'freq,trial,truth,x,y,echo_leak,pilot_ici_over_noise,delay_raw,nu_raw,T_raw,delay_diag,nu_diag,T_diag\n');
snr=15;n0=10^(-snr/10);rng(6951,'twister');z=zeros(2,cal);
for j=1:2
 for k=1:cal
    Y=matched_rx(c,100,500,-inf,snr);
    [~,~,z(j,k)]=detect(c,h,Y,n0);
 end
end
b=sort(z(1,:));thr=b(ceil(cal*.99));
fid=fopen(fullfile(p,'null.csv'),'w');
fprintf(fid,'cal_size,validation_size,threshold,validation_fa,validation_rate\n');
fprintf(fid,'%d,%d,%.12g,%d,%.12g\n',cal,cal,thr,sum(z(2,:)>thr),mean(z(2,:)>thr));fclose(fid);
for freq=[50 100 300 400 450 475 490 500 510 525 550 600 900 950 975 990 1000 1010 1025 1050 1100 1300]
 rng(8432,'twister');
 for k=1:n
   gap=95+10*rand;[Y,D,xy,leak,iciN]=matched_rx(c,gap,freq,-8.7,snr);
   [a,v,s]=detect(c,h,Y,n0);[d,w,u]=detect(c,h,D,n0);
   fprintf(f,[repmat('%.12g,',1,12) '%.12g\n'],freq,k,gap,xy,leak,iciN,a,v,s,d,w,u);
 end
 fprintf('freq=%d\n',freq);
end
fclose(f);
end
function [t,v,s]=detect(c,h,Y,n0)
[t,v,~,s2]=profiled_b(h,Y,n0);
s1=max(0,max(mean(abs(h.D(:,h.idx(1,:))'*Y).^2,2)-n0))^2;
s=(s2-s1)/(n0*max(mean(sum(abs(Y).^2,1))-c.K*n0,n0));
end
