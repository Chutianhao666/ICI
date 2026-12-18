function [q,it,score]=pilot_evidence(c,h,Y,n0)
% Y is K-by-M, after pilot removal. q(1:3) in ns, ns and signed Hz.
% Calibrate score on independent single-path data for each configuration.
assert(n0>0 && isequal(size(Y),[c.K c.M]));
 [tau,b,ee]=general_score(h,Y,n0);[q,it,cost2]=refine_cpe(c,Y,[ee;tau;b],false,2001);
 % One common magnitude and a free phase per pilot; search common timing.
 fn=@(a) -sum(abs(exp(c.u*a)'*Y))^2/(c.M*c.K);
 grid=-400:20:1000;[~,k]=max(sum(abs(exp(c.u*grid)'*Y),2));
 [~,v1]=fminbnd(fn,grid(k)-21,grid(k)+21);
 cost1=norm(Y,'fro')^2+v1;
 score=(cost1-cost2)/n0;
end
