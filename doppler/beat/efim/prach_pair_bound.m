function prach_pair_bound()
% Idealized two-path preamble, conditional CRB, no unknown phase drift.
% Two receiver branches have independent unknown complex gains, and share
% delays and frequencies. Reference frequency includes oscillator offset.
% No CP, front-end filtering, detection, interference or path selection.
N=4096;L=839;Fs=5.12e6;k=(-419:419)';n=(0:L-1)';
zc=exp(-1i*pi*n.*(n+1)/L);
X=zeros(N,1);X(mod(k,N)+1)=fft(zc+conj(zc));
X=X*N/norm(X); % unit average power per time sample
z=zeros(N,1);z(mod(k,N)+1)=-2i*pi*k*(Fs/N)*1e-9;
w=2i*pi*((0:N-1)'-N/2)/Fs;
d=@(tau,v) ifft(X.*exp(z*tau)).*exp(w*v);
dt=@(tau,v) ifft(X.*z.*exp(z*tau)).*exp(w*v);
e=3e9/Fs;u=d(e,0);du=dt(e,0);snr=5;
assert(abs(mean(abs(u).^2)-1)<1e-10)
f=fopen('prach_pair_bound.csv','w');assert(f>0)
fprintf(f,'gap_ns,echo_db,nu_hz,sd_gap_p50_ns,sd_gap_p90_ns,sd_nu_p50_hz,sd_nu_p90_hz\n');
angles=(0:15)*2*pi/16;[a,b]=ndgrid(angles,angles);
for gap=[100 280]
 for db=[-8.7 3]
  for nu=[-100 -50 0 50 100]
    v=d(e+gap,nu);dv=dt(e+gap,nu);
    Dt=(d(e+gap+.001,nu)-d(e+gap-.001,nu))/.002;
    Df=(d(e+gap,nu+.001)-d(e+gap,nu-.001))/.002;
    assert(norm(Dt-dv)/norm(dv)<1e-7 && norm(Df-w.*v)/norm(w.*v)<1e-7)
    % Remove complex gains separately per branch before real Fisher Gram.
    [Q,~]=qr([u v],0);J=[du dv w.*u w.*v];J=J-Q*(Q'*J);
    G=J'*J;sd=zeros(numel(a),2);
    for j=1:numel(a)
       F=zeros(4);
       for h=10^(db/20)*exp(1i*[a(j) b(j)])
         % Coordinates: common delay, gap, common frequency, relative shift
         H=[1 0 0 0;h h 0 0;0 0 1 0;0 0 h h];
         F=F+real(H'*G*H);
       end
       F=2*10^(snr/10)*F;
       assert(rcond(F)>1e-12)
       C=F\eye(4);sd(j,:)=sqrt([C(2,2) C(4,4)]);
       if j==44
          A=[J(:,1)+J(:,2)*h J(:,2)*h J(:,3)+J(:,4)*h J(:,4)*h];
          h=10^(db/20)*exp(1i*a(j));
          A=[A;J(:,1)+J(:,2)*h J(:,2)*h J(:,3)+J(:,4)*h J(:,4)*h];
          A=[real(A);imag(A)];r=A(:,4)-A(:,1:3)*(A(:,1:3)\A(:,4));
          assert(abs(sd(j,2)*sqrt(2*10^(snr/10))*norm(r)-1)<1e-8)
       end
    end
    sd=sort(sd,1);p50=median(sd,1);p90=sd(ceil(.9*size(sd,1)),:);
    fprintf(f,'%d,%.1f,%d,%.8g,%.8g,%.8g,%.8g\n',gap,db,nu,p50(1),p90(1),p50(2),p90(2));
  end
 end
end
fclose(f);
end
