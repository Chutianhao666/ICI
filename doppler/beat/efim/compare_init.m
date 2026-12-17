function compare_init(n,reps)
% Replay earlier paired windows. Timing includes initialization and refinement.
if nargin<1,n=500;end
if nargin<2,reps=5;end
p=fileparts(mfilename('fullpath'));c=beat_model;h=product_setup(c);
rng(2412,'twister');N0=10^(-1.5);Y=zeros(72,8,n); truth=zeros(1,n);
for j=1:n
 xy=[75+55*rand,65+40*rand];[W,truth(j)]=geom_rx(c,xy,350,-8.7,15,0,-inf);
 phi=kron(randn(1,4),[1 1])*pi/180;Y(:,:,j)=W.*exp(1i*10*phi);
end
f=fopen(fullfile(p,'timed.csv'),'w');
fprintf(f,'round,trial,method,truth,init,final,nu,iterations,accepted,evals,init_ms,refine_ms,total_ms\n');
for r=0:reps
 for j=1:n
    if r==0 && j>12,break;end
    W=Y(:,:,j);
    for k=mod((0:1)+r+j,2)+1
        q=tic;
        if k==1
           o=beat_fit(c,abs(W).^2-N0);e=0;t=o(3,1);v=o(3,2);
        else
           [t,v,e]=profiled_b(h,W,N0);
        end
        u=toc(q);
        [z,nu,it,ac,ne]=phase_start(c,W,e,t,v);
        w=toc(q);
        if r>0
          fprintf(f,'%d,%d,%d,%.12g,%g,%.12g,%.12g,%d,%d,%d,%.9g,%.9g,%.9g\n',r,j,k,truth(j),t,z,nu,it,ac,ne,u*1000,(w-u)*1000,w*1000);
        end
    end
 end
 fprintf('Round %d completed\n',r);
end
fclose(f);
end
