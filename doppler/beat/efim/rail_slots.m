function c=rail_slots(slots)
% NR normal CP at 15 kHz. Pilot symbols indexed from 0. Time origin is
% the middle of the full observation span (also for asymmetric schedules).
assert(isvector(slots) && all(diff(slots)>0) && all(slots==round(slots)));
c=beat_model(numel(slots),10,10,600);
c.fc=900e6;
nfft=256; cp=18*ones(1,14);cp([1 8])=20;
fs=nfft*15000; assert(sum(nfft+cp)==fs/1000);
mid=(cumsum(nfft+cp)-(nfft+1)/2)/fs;
t=reshape((slots(:)/1000+mid([3 12])).',[],1);
c.t=t-(max(t)+min(t))/2;
% Only general_model and general_fit support complex temporal moments.
c=rmfield(c,{'V','mu','c2','vc','vs'});
end
