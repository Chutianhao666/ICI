function audit_source()
% Reproduce verify_efim.py's exact phase and SNR conventions. Delays in ns.
c=beat_model; tbar=(1.5+6.5/14)*1e-3;
b=10^(-8.7/20);snr=15-10*log10(1+b^2);N0=10^(-snr/10);
f=fopen('audit_source.csv','w');assert(f>0);
fprintf(f,'nu,original_limit,finite_sd,phase_scan_max_sd,phase_at_max_deg,phase_min_info_limit_deg,rankN0\n');
for nu=[0:50:600 1000]
 phase=2*pi*nu*tbar;
 q=exp(2i*pi*nu*(c.t+tbar));r=real(mean(q));
 J=2*c.M*sum(abs(c.u).^2)/N0*b^2*(1-r^2)/(1+b^2+2*b*r);
 [~,rk]=efim_raw(c,0,nu,phase,-8.7,snr,1);
 val=arrayfun(@(p) efim_raw(c,100,nu,phase+p*pi/180,-8.7,snr,1),0:359);
 [mx,id]=max(val); phiLim=mod(-angle(mean(q))*180/pi,360);
 if abs(mean(q))<1e-10 || rk<13,phiLim=NaN;end
 fprintf(f,'%.12g,%.12g,%.12g,%.12g,%d,%.12g,%d\n',nu,1/sqrt(J),val(1),mx,id-1,phiLim,rk);
end
fclose(f);
end
