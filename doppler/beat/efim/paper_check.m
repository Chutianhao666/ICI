function paper_check()
% Independent check against paper.pdf. No input data needed.
c=beat_model;rho=10^(-8.7/20);N0=10^(-1.5);K=c.K;M=c.M;
t0=(1.5+6.5/14)*1e-3;
f=fopen('paper_tables.csv','w');assert(f>0);
fprintf(f,'nu,abs_c1,abs_c2,G,kappa_regular,reported_sd,centered_sd,time_origin_sd,zero_based_sd,scan_worst_sd,phase_deg,rankN0,sd_10ns,sd_1ns,sd_0p1ns\n');
refs=[0 Inf;50 7.80;100 4.60;200 3.95;300 4.33;400 4.08;500 4.13;600 4.19];
for nu=[0 25 50 100 125 200 300 400 500 600 1000]
 q=exp(2i*pi*nu*c.t);r=abs(mean(q));s=abs(mean(q.^2));h=(1-r^2)*(1+rho^2)/(1+rho^2+2*rho*r);
 ref=refs(refs(:,1)==nu,2);if isempty(ref),ref=NaN;end
 sd=@(tau,phi) efim_raw(c,tau,nu,phi,-8.7,15,1);
 [~,rank0]=efim_raw(c,0,nu,0,-8.7,15,1);
 a=sd(100,0);b=sd(100,2*pi*nu*t0);d=sd(100,2*pi*(nu*t0-1.065e6*1e-7));
 vals=arrayfun(@(p) sd(100,p*pi/180),0:359);[mx,id]=max(vals);
 fprintf(f,[repmat('%.12g,',1,14),'%.12g\n'],nu,r,s,(1-s)/2,h,ref,a,b,d,mx,id-1,rank0,sd(10,0),sd(1,0),sd(.1,0));
end
fclose(f);
% Gauge A real, B polar, all M phases free. Check by central differences.
z=repmat(c.u,M,1); w=kron(2i*pi*c.t,ones(K,1));P=kron(eye(M),ones(K,1));
mu=@(x) exp(1i*P*x(7:end)+z*x(1)).*(x(4)+x(5)*exp(1i*x(6)+z*x(2)+w*x(3)));
f=fopen('jacobian.csv','w');fprintf(f,'nu,phi,max_col_err,sd_gauge,sd_svd,rel_err\n');
for nu=[0 50 100 200 300 400 500 600 1000]
 for phi=[0 .48 1.17]
   x=[-7;100;nu;1;rho;phi;(1:M)'/2];y=mu(x);
   a=exp(1i*P*x(7:end)+z*x(1));b=y-a;
   D=[z.*y z.*b w.*b a b/rho 1i*b 1i*P.*y];
   step=diag([.001 .001 .001 1e-5*ones(1,3+M)]);err=0;
   for i=1:numel(x)
     num=(mu(x+step(:,i))-mu(x-step(:,i)))/(2*step(i,i));
     err=max(err,norm(num-D(:,i))/norm(D(:,i)));
   end
   G=[real(D);imag(D)];d=G(:,2);G(:,2)=[];
   sd=sqrt(N0/2)/norm(d-G*(G\d));
   direct=efim_raw(c,100,nu,phi,-8.7,15,1);
   rel=abs(sd/direct-1);assert(rel<1e-9 && err<1e-8);
   fprintf(f,'%d,%.8g,%.12g,%.12g,%.12g,%.12g\n',nu,phi,err,sd,direct,rel);
 end
end
fclose(f);
end
