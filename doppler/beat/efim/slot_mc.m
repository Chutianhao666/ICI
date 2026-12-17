function slot_mc(n,mode)
% Common random numbers across masks, independent windows within each frequency.
% Mode 0: two constant magnitudes. Mode 1: 4 dB end-to-end echo variation.
if nargin<1,n=400;end
if nargin<2,mode=0;end
assert(ismember(mode,[0 1]))
masks=[0 2 4 6;0 1 4 6;0 1 3 6;0 1 2 3;0 1 5 6];
grid=[50 100 150 190 250 300 350 400 450 475 490 500 510 525 550 575];
if mode==1,grid=[100 190 350 475 500 525 550];end
snr=15;N0=10^(-snr/10);
f=fopen(sprintf('slot_mc_%d.csv',mode),'w');assert(f>0);
fprintf(f,'slots,hz,trial,truth_ns,estimate_ns,nu_est_hz,common_ns,ici_over_noise\n')
for i=1:size(masks,1)
 s=masks(i,:);c=rail_slots(s);h=general_model(c);
 for v=grid
   rng(34337+v+mode*600,'twister')
   for j=1:n
     gap=95+10*rand;
     [Y,~,~,~,ic]=matched_rx(c,gap,v,-8.7,snr,620,-inf,mode*4);
     [a,b,e]=general_fit(h,Y,N0);
     fprintf(f,'%d%d%d%d,%d,%d,%.12g,%d,%d,%d,%.9g\n',s,v,j,gap,a,b,e,ic);
   end
 end
 fprintf('mode %d, slots %d%d%d%d done\n',mode,s)
end
fclose(f);
end
