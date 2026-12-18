function geometry_bound(file)
% Two pilot symbol centres and a direct path predicted from geometry.
% Bounds apply to static scatterers and a common train speed, without phase noise.
% All Dopplers are physical, excluding oscillator error.
if nargin<1,file='geometry.csv';end
fid=fopen(file,'w');assert(fid>0);
fprintf(fid,'GHz,kmh,scs_kHz,interval_ms,period_Hz,fd_Hz,unknown_los_width,known_los_width,unique_unknown,unique_known,los_error_margin_Hz,max_abs_los_for_symmetric_pair_Hz\n');
for df=[15000 30000]
 N=256;cp=18*ones(1,14);cp(1)=18+2*df/15000;if df==15000,cp(8)=20;end
 t=(cumsum(cp+N)-(N+1)/2)/(N*df);
 T=t(12)-t(3);P=1/T;
 for fc=[.9 2.1]
  for v=[350 500]
   fd=fc*1e9*v/3.6/299792458;
   % A negative margin means even perfect LoS knowledge doesn't guarantee uniqueness.
   margin=P/2-fd;
   fprintf(fid,'%.1f,%d,%d,%.9f,%.6f,%.6f,%.6f,%.6f,%d,%d,%.6f,%.6f\n',...
    fc,v,df/1e3,T*1e3,P,fd,4*fd,2*fd,4*fd<P,2*fd<P,margin,-margin);
   if fc==2.1 && v==350 && df==15000
    assert(2*fd<P && P<4*fd && margin>96 && margin<98)
   end
   if fc==2.1 && v==500 && df==30000,assert(2*fd<P && P<4*fd);end
  end
 end
end
fclose(fid);
end
