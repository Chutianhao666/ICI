function out=reopen_pair(Y,x,fs,fc,lags,Z,n0,threshold)
% Retrospective demonstration. Y: raw N-by-R preamble, x: periodic template.
% fc = coarse total offset (Hz), lags = one or two TP delays (samples).
% Z: 36-by-8 despread pilots ordered as in near_pilots. n0: noise variance.
% Caller provides the single-path calibrated threshold. When rejected the
% caller may retain its single-path fit; no gain is inferred from the pilots.
here=fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','doppler','beat','efim'),fullfile(here,'..','frequency_reference'))
assert(ismember(numel(lags),[1 2]) && isscalar(threshold) && isfinite(threshold))
c=bridge_model([0 1 4 6]);
[q,~,score]=pilot_evidence(c,general_model(c),Z,n0);
out.score=score;out.gapNs=q(2);out.dnuHz=q(3);
out.accept=score>threshold && q(2)>=20 && q(2)<=820 && q(2)*fs*1e-9<=8;
out.paths=[];
if ~out.accept,return;end
if isscalar(lags),lags=[lags lags];end
out.paths=two_start_pair(Y,x,fs,fc,lags,q(2),q(3),800);
end
