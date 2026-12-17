function third_grid(n)
if nargin==0,n=150;end
p=fileparts(mfilename('fullpath'));c=beat_model;h=product_setup(c);
f=fopen(fullfile(p,'third.csv'),'w');
fprintf(f,'delay3,power3,n,rmse_ns,median_abs_ns,ok30,closer_to_third\n');
for delay3=[150 200 280 400 620 800]
 for db=[-inf -45 -40 -35 -30 -25 -20 -15]
    rng(7731,'twister'); d=zeros(1,n); wrong=d;
    for j=1:n
       gap=95+10*rand;
       Y=matched_rx(c,gap,152,-8.7,15,delay3,db);
       t=profiled_b(h,Y,10^(-1.5));
       d(j)=abs(t-gap);wrong(j)=d(j)>abs(t-delay3);
    end
    fprintf(f,'%.12g,%.12g,%d,%.12g,%.12g,%.12g,%.12g\n',delay3,db,n,sqrt(mean(d.^2)),median(d),mean(d<=30),mean(wrong));
 end
end
fclose(f);
end
