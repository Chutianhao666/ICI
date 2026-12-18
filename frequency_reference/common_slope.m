function beta=common_slope(S,St,H,t,energy)
% Local derivative of a fitted common frequency w.r.t. later-path frequency.
% S: two N-by-1 unrotated templates; St: derivatives w.r.t. a common delay.
% H: 2-by-R complex gains, t: N sample times (s), energy: R positive weights'
% denominators. Constant relative delay, unregularized least squares.
assert(size(S,2)==2 && size(H,1)==2 && isequal(size(St),size(S)))
assert(size(S,1)==numel(t) && numel(energy)==size(H,2) && all(energy>0))
[Q,R]=qr(S,0);assert(rcond(R)>1e-10)
scale=sqrt(reshape(energy,1,[]));w=2i*pi*t(:);
u=project(St*H);
a=project(bsxfun(@times,w,S*H));
b=project(bsxfun(@times,w,S(:,2)*H(2,:)));
if norm(u)>0
 u=u/norm(u);a=a-u*(u'*a);b=b-u*(u'*b);
end
assert(norm(a)>1e-14)
beta=(a'*b)/(a'*a);
    function z=project(v)
        v=bsxfun(@rdivide,v-Q*(Q'*v),scale);
        z=[real(v(:));imag(v(:))];
    end
end
