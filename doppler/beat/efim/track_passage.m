function track_passage()
% Fixed sites selected once by the two geometric anchor cases. No moving
% reflector or re-optimization as x varies. Duration is conditional on visibility.
c=bridge_model([0 1 4 6]);B=c.bs;C=c.light;fc=c.fc;
f=fopen('track_passage.csv','w');assert(f>0);
fprintf(f,'gap_anchor_ns,speed_kmh,site_x,site_y,x_start,x_end,ms_in_band,min_gap_ns,max_gap_ns,peak_phase_residual_rad,max_gap_change_ns\n')
dist=@(x,P) sqrt((x-P(1)).^2+P(2)^2+P(3)^2);
for gap=[100 280]
 ux=(c.losHz-1000)/c.fd;dir=[ux -sqrt(1-ux^2) 0];
 L=c.los+gap*C*1e-9;S=dir*(L^2-c.los^2)/(2*(L-dir*B.'));
 len=@(x) dist(x,S)+norm(B-S)-dist(x,B);
 for speed=[350 500]
   v=speed/3.6;
   freq=@(x) v*fc/C*((S(1)-x)./dist(x,S)-(B(1)-x)./dist(x,B));
   a=fzero(@(x) freq(x)+950,[-200 200]);b=fzero(@(x) freq(x)+1050,[-200 200]);
   x=linspace(a,b,251)';t=linspace(min(c.t),max(c.t),101);
   dl=len(x+v*t)-len(x);err=-2*pi*fc/C*dl-2*pi*freq(x)*t;
   assert(max(abs(freq(x)+1000))<50.001 && a<b);
   fprintf(f,'%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n',gap,speed,S(1:2),a,b,(b-a)/v*1000,len(a)*1e9/C,len(b)*1e9/C,max(abs(err(:))),max(max(dl,[],2)-min(dl,[],2))*1e9/C)
 end
end
fclose(f);
end
