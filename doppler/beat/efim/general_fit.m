function [t,v,e,peak]=general_fit(h,Y,n0)
% Evaluate the same analytic projection on a coarse grid and a fine patch.
T=1:4:numel(h.ts); V=1:4:numel(h.vs);E=1:2:numel(h.es);
[t0,v0,e0]=general_score(h,Y,n0,T,V,E);
[t,v,e,peak]=general_score(h,Y,n0,find(abs(h.ts-t0)<=40),...
    find(abs(h.vs-v0)<=40),find(abs(h.es-e0)<=10));
end
