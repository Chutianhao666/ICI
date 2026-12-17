function general_check()
rng(814,'twister');c=beat_model(4,10,10,1400);K=c.K;M=c.M;n0=.03;
f=fopen(fullfile(fileparts(mfilename('fullpath')),'check.csv'),'w');
fprintf(f,'layout,trial,relative_error,phase_error\n');
for j=1:3
 c=beat_model(4,10,10,1400);
 if j==2,c=stagger(c);elseif j==3,c=mixed(c);end
 h=general_model(c);if j<3,h0=product_setup(c);end
 for k=1:30
    t=randi(numel(h.ts));v=randi(numel(h.vs));e=randi(numel(h.es));
    if k==1,t=1;v=141;elseif k==2,v=241;elseif k==3,v=191;end
    a=exp(c.u*h.es(e))/sqrt(K);b=exp(c.u*(h.es(e)+h.ts(t)))/sqrt(K);
    Y=randn(K,M)+1i*randn(K,M);
    [~,~,~,s]=general_score(h,Y,n0,t,v,e);
    F=zeros(K*K*M,4);R=zeros(K*K*M,1);
    for m=1:M
        W=exp(2i*pi*c.t(m)*h.vs(v))*b*a';
        F((m-1)*K*K+(1:K*K),:)=reshape(cat(3,a*a',b*b',W+W',-1i*(W-W')),[],4);
        R((m-1)*K*K+(1:K*K))=reshape(Y(:,m)*Y(:,m)'-n0*eye(K),[],1);
    end
    G=[real(F);imag(F)];z=[real(R);imag(R)];exact=norm(G*(G\z))^2/M;
    dif=abs(exact-s)/max(1,abs(exact));assert(dif<1e-7);
    [t1,v1,e1,x]=general_fit(h,Y,n0);
    [t2,v2,e2,y]=general_fit(h,Y.*exp(2i*pi*rand(1,M)),n0);
    assert(isequal([t1 v1 e1],[t2 v2 e2]) && abs(x-y)<1e-7)
    if j<3
        [tt,vv,ee,xx]=profiled_b(h0,Y,n0);
        assert(isequal([t1 v1 e1],[tt vv ee]) && abs(xx-x)<1e-7);
    end
    fprintf(f,'%d,%d,%.9g,%.9g\n',j,k,dif,abs(x-y));
 end
end
fclose(f);disp('90 explicit checks including asymmetric pilot patterns passed');
end
