function rank_check()
% Verify the one-sided limit at a two-phase Doppler in the per-pilot model.
c=beat_model;db=-8.7;snr=15;N0=10^(-snr/10);a=1;
p=fileparts(mfilename('fullpath'));f=fopen(fullfile(p,'two_phase.csv'),'w');
fprintf(f,'nu,phase,smin,rankH,J_limit,J_endpoint,J_0p01,J_0p00001,sd_limit,sd100\n');
fac=2*sum(abs(c.u).^2)/N0;worst=0;worst2=0;
for nu=[1000 -1000]
 q=exp(2i*pi*nu*c.t);
 for phi=2*pi*((0:47)+.37)/48
    b=10^(db/20)*exp(1i*phi); z=a+b*q;
    L=real(conj(z).*[ones(c.M,1),q,1i*q]);
    [~,D,V]=svd(L,0);assert(D(2,2)>1e-6 && D(3,3)<1e-12);
    v=V(:,end);h=q.*(a*(v(2)+1i*v(3))-b*v(1))./z;
    F=[real(z) real(h);imag(z) imag(h)];s=svd(F);assert(s(end)>1e-6);
    y=[real(b*q);imag(b*q)];J=fac*norm(y-F*(F\y))^2;
    [~,r,J0]=efim_raw(c,0,nu,phi,db,snr,1);
    [~,~,Ju]=efim_raw(c,.01,nu,phi,db,snr,1);
    [~,~,Jl]=efim_raw(c,1e-5,nu,phi,db,snr,1);
    sd=efim_raw(c,100,nu,phi,db,snr,1);
    fprintf(f,'%d,%.12g,%.12g,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n',nu,phi,s(end),r,J,J0,Ju,Jl,1/sqrt(J),sd);
    worst=max(worst,abs(J-Jl)/J);worst2=max(worst2,abs(J-Ju)/J);
 end
end
fprintf('Two-phase check: max relative gap vs 1e-5 ns %.6g, vs .01 ns %.6g\n',worst,worst2);
fclose(f);
end
