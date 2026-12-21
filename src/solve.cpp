// cosmological transitions: collision-generated vortical (transverse) flow in a Higgsless
// first-order phase transition simulation, with L/T decomposition and
// GW source split (LL, TT, mixed LT) via TT-projected stress integrals.
//
// Model: perfect relativistic fluid, bag EoS  e = e_th + eps, p = e_th/3 - eps,
// w = 4 e_th/3, alpha = eps0 / e_th(nucleation) (e_th0 = 1).
// eps(x,t) = eps0 * 0.5*(1+tanh((D(x) - v_w t)/d)),   D(x)=min_n(|x-x_n|_per + v_w t_n)
// (exact multi-bubble wall location for constant non-runaway v_w; Higgsless model
//  of Jinno-Konstandin-Rubira). Conservation d_mu T^{mu nu}=0 solved with
// 2nd-order finite-volume (MC-limited primitive reconstruction, Rusanov flux),
// SSP-RK2, periodic box, dx=1.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <vector>
#include <string>
#include <random>
#include <complex>
#include <algorithm>
#include <omp.h>
#include <fftw3.h>

typedef std::complex<double> cplx;
static int N; static size_t NC, NH; // NC=N^3, NH = N*N*(N/2+1)
static int pc; static double s2e=1./3, slow=0, growth=0, H=0, span=1;
static double alpha_, vw, dwall, cs = 1.0/std::sqrt(3.0);
static inline size_t IDX(int x,int y,int z){ return ((size_t)x*N + y)*N + z; }

// fields
static double *E,*Sx,*Sy,*Sz;           // conserved
static double *E0,*Sx0,*Sy0,*Sz0;       // RK stage copy
static double *rE,*rSx,*rSy,*rSz;       // rhs
static double *Pe,*Pux,*Puy,*Puz,*Peps; // primitives (e_th, u=gamma v), eps
static float *Dm;                       // wall-arrival field D(x)
static double *rbuf; static double *qr[3]; static double *qLr[3];
static fftw_complex *cbuf, *qk[3];
static fftw_complex *Ahp[3][2], *Ahx[3][2]; // [set: LL,TT,MIX][sign +,-]
static fftw_complex *hp, *hx;
static fftw_plan pf, pb;

static inline double advance(double t){
  return vw*t*(1-0.5*slow*std::clamp(t/span,0.,1.)+growth*0.5*std::clamp(t/span,0.,1.));
}
static inline double epsfun(double D, double t){ return alpha_*0.5*(1.0+std::tanh((D - advance(t))/dwall)); }

static void prims(double t){
  #pragma omp parallel for schedule(static)
  for(size_t i=0;i<NC;i++){
    double ep = epsfun(Dm[i], t); Peps[i]=ep;
    double Ep = E[i]-ep; if(Ep<1e-12) Ep=1e-12;
    double s2 = Sx[i]*Sx[i]+Sy[i]*Sy[i]+Sz[i]*Sz[i]; double s=std::sqrt(s2);
    double x = s/Ep; if(x>0.999999) x=0.999999;
    double v = 2*x/(1+s2e+std::sqrt((1+s2e)*(1+s2e)-4*s2e*x*x));
    double g2 = 1.0/(1.0-v*v);
    double e = Ep/((1+s2e)*g2-s2e);
    double gv = std::sqrt(g2)*v; double f = (s>0)? gv/s : 0.0;
    Pe[i]=e; Pux[i]=Sx[i]*f; Puy[i]=Sy[i]*f; Puz[i]=Sz[i]*f;
  }
}
static inline double mc(double a,double b){ // MC limiter: a=left diff, b=right diff
  if(a*b<=0) return 0.0; double c=0.5*(a+b);
  double m = std::min(std::fabs(c), 2.0*std::min(std::fabs(a),std::fabs(b)));
  return c>0? m : -m;
}
// flux in direction n of state (e,u[3]) with eps at face; also returns cons and max speed
static inline void flux(const double *P, double ep, int n, double *F, double *U, double &a){
  double e=P[0]; double u2=P[1]*P[1]+P[2]*P[2]+P[3]*P[3]; double g=std::sqrt(1.0+u2);
  double w=(1+s2e)*e, p=e*s2e-ep;
  U[0]=w*g*g-p; // eps identical on both sides of face -> cancels in UR-UL
  U[1]=w*g*P[1]; U[2]=w*g*P[2]; U[3]=w*g*P[3];
  double un=P[1+n];
  F[0]=U[1+n];
  F[1]=w*P[1]*un; F[2]=w*P[2]*un; F[3]=w*P[3]*un; F[1+n]+=p;
  double v=std::sqrt(u2)/g; a=(v+cs)/(1.0+v*cs);
}
static void rhs(double t){
  prims(t);
  #pragma omp parallel for collapse(2) schedule(static)
  for(int x=0;x<N;x++) for(int y=0;y<N;y++) for(int z=0;z<N;z++){
    size_t c=IDX(x,y,z); double acc[4]={0,0,0,0};
    for(int n=0;n<3;n++){
      size_t id[5];
      for(int o=-2;o<=2;o++){ int xx=x,yy=y,zz=z; if(n==0) xx=(x+o+N)%N; else if(n==1) yy=(y+o+N)%N; else zz=(z+o+N)%N; id[o+2]=IDX(xx,yy,zz); }
      double Pv[5][4];
      for(int k=0;k<5;k++){ Pv[k][0]=Pe[id[k]]; Pv[k][1]=Pux[id[k]]; Pv[k][2]=Puy[id[k]]; Pv[k][3]=Puz[id[k]]; }
      double sl[3][4];
      for(int k=1;k<=3;k++) for(int m=0;m<4;m++) sl[k-1][m]=mc(Pv[k][m]-Pv[k-1][m], Pv[k+1][m]-Pv[k][m]);
      for(int f=0;f<2;f++){ // f=0: face c-1/2 (cells 1,2), f=1: face c+1/2 (cells 2,3)
        int iL=1+f, iR=2+f; double PL[4],PR[4];
        for(int m=0;m<4;m++){ PL[m]=Pv[iL][m]+0.5*sl[iL-1][m]; PR[m]=Pv[iR][m]-0.5*sl[iR-1][m]; }
        double ep=0.5*(Peps[id[iL]]+Peps[id[iR]]);
        double FL[4],FR[4],UL[4],UR[4],aL,aR; flux(PL,ep,n,FL,UL,aL); flux(PR,ep,n,FR,UR,aR);
        double a=std::max(aL,aR);
        double sg = f? -1.0: 1.0;
        for(int m=0;m<4;m++) acc[m]+= sg*(0.5*(FL[m]+FR[m]) - 0.5*a*(UR[m]-UL[m]));
      }
    }
    rE[c]=acc[0]; rSx[c]=acc[1]; rSy[c]=acc[2]; rSz[c]=acc[3];
  }
}
static void step(double &t, double dt){
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){ E0[i]=E[i]; Sx0[i]=Sx[i]; Sy0[i]=Sy[i]; Sz0[i]=Sz[i]; }
  rhs(t);
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){ E[i]+=dt*rE[i]; Sx[i]+=dt*rSx[i]; Sy[i]+=dt*rSy[i]; Sz[i]+=dt*rSz[i]; }
  rhs(t+dt);
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){
    E[i]=0.5*(E0[i]+E[i]+dt*rE[i]); Sx[i]=0.5*(Sx0[i]+Sx[i]+dt*rSx[i]);
    Sy[i]=0.5*(Sy0[i]+Sy[i]+dt*rSy[i]); Sz[i]=0.5*(Sz0[i]+Sz[i]+dt*rSz[i]); }
  t+=dt;
}
// ---------- spectral helpers ----------
static inline void kvec(size_t ik, double &kx,double &ky,double &kz, int &nx,int &ny,int &nz){
  int NZ=N/2+1; int z=ik%NZ; size_t r=ik/NZ; int y=r%N; int x=r/N;
  nx = x<=N/2? x : x-N; ny = y<=N/2? y: y-N; nz=z;
  double f=2*M_PI/N; kx=f*nx; ky=f*ny; kz=f*nz;
}
static inline double wr2c(int nz){ return (nz==0 || nz==N/2)? 1.0: 2.0; }
static void fft_r2c(const double *in, fftw_complex *out){
  std::memcpy(rbuf,in,NC*sizeof(double)); fftw_execute_dft_r2c(pf, rbuf, out);
}
static void fft_c2r(const fftw_complex *in, double *out){
  std::memcpy(cbuf,in,NH*sizeof(fftw_complex)); fftw_execute_dft_c2r(pb, cbuf, out);
  double s=1.0/NC;
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++) out[i]*=s;
}
static int NB; // number of shell bins
// project field qk into L part (in place into out); returns nothing
static void projL(fftw_complex **in, fftw_complex **out){
  #pragma omp parallel for
  for(size_t ik=0;ik<NH;ik++){
    double kx,ky,kz; int a,b,c; kvec(ik,kx,ky,kz,a,b,c); double k2=kx*kx+ky*ky+kz*kz;
    cplx f0(in[0][ik][0],in[0][ik][1]), f1(in[1][ik][0],in[1][ik][1]), f2(in[2][ik][0],in[2][ik][1]);
    cplx kd = (k2>0)? (kx*f0+ky*f1+kz*f2)/k2 : cplx(0,0);
    cplx L[3]={kd*kx,kd*ky,kd*kz};
    for(int m=0;m<3;m++){ out[m][ik][0]=L[m].real(); out[m][ik][1]=L[m].imag(); }
  }
}
// shell spectra of L and T parts of vector field (given its FFT in qk)
static void LTspec(fftw_complex **fk, std::vector<double> &PL, std::vector<double> &PT, double &fracT){
  PL.assign(NB,0); PT.assign(NB,0);
  int nt=omp_get_max_threads(); std::vector<double> bl(nt*NB,0), bt(nt*NB,0);
  #pragma omp parallel
  { int th=omp_get_thread_num();
    #pragma omp for
    for(size_t ik=0;ik<NH;ik++){
      double kx,ky,kz; int a,b,c; kvec(ik,kx,ky,kz,a,b,c); double k2=kx*kx+ky*ky+kz*kz; if(k2==0) continue;
      cplx f[3]; for(int m=0;m<3;m++) f[m]=cplx(fk[m][ik][0],fk[m][ik][1]);
      cplx kd=(kx*f[0]+ky*f[1]+kz*f[2]); double pl=std::norm(kd)/k2;
      double tot=std::norm(f[0])+std::norm(f[1])+std::norm(f[2]); double pt=std::max(tot-pl,0.0);
      int bin=(int)std::lround(std::sqrt((double)a*a+(double)b*b+(double)c*c)); if(bin>=NB) continue;
      double wgt=wr2c(c); bl[th*NB+bin]+=wgt*pl; bt[th*NB+bin]+=wgt*pt;
    }
  }
  double norm=1.0/((double)NC*(double)NC); double sL=0,sT=0;
  for(int t=0;t<nt;t++) for(int b=0;b<NB;b++){ PL[b]+=bl[t*NB+b]*norm; PT[b]+=bt[t*NB+b]*norm; }
  for(int b=0;b<NB;b++){ sL+=PL[b]; sT+=PT[b]; }
  fracT = (sL+sT>0)? sT/(sL+sT) : 0;
}
static void fill_v(double **o){ // three-velocity v
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){ double g=std::sqrt(1+Pux[i]*Pux[i]+Puy[i]*Puy[i]+Puz[i]*Puz[i]); o[0][i]=Pux[i]/g; o[1][i]=Puy[i]/g; o[2][i]=Puz[i]/g; }
}
static void fill_q(double **o){ // enthalpy-weighted four-velocity sqrt(w) gamma v
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){ double s=std::sqrt((1+s2e)*Pe[i]); o[0][i]=s*Pux[i]; o[1][i]=s*Puy[i]; o[2][i]=s*Puz[i]; }
}
static void fill_S(double **o){
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){ o[0][i]=Sx[i]; o[1][i]=Sy[i]; o[2][i]=Sz[i]; }
}
// GW accumulation: stress sets from qL, qT = q - qL
static void gw_accumulate(double t, double dts){
  fill_q(qr); for(int m=0;m<3;m++) fft_r2c(qr[m], qk[m]);
  projL(qk, qk); // qk now holds L part
  for(int m=0;m<3;m++) fft_c2r(qk[m], qLr[m]);
  const int II[6]={0,1,2,0,0,1}, JJ[6]={0,1,2,1,2,2};
  for(int set=0;set<3;set++){
    #pragma omp parallel for
    for(size_t ik=0;ik<NH;ik++){ hp[ik][0]=hp[ik][1]=hx[ik][0]=hx[ik][1]=0; }
    for(int c=0;c<6;c++){
      int i=II[c], j=JJ[c];
      #pragma omp parallel for
      for(size_t r=0;r<NC;r++){
        double Li=qLr[i][r], Lj=qLr[j][r], Ti=qr[i][r]-Li, Tj=qr[j][r]-Lj;
        rbuf[r] = set==0? Li*Lj : set==1? Ti*Tj : (Li*Tj+Ti*Lj);
      }
      fftw_execute_dft_r2c(pf, rbuf, cbuf);
      double sym = (i==j)? 1.0 : 2.0;
      #pragma omp parallel for
      for(size_t ik=0;ik<NH;ik++){
        double kx,ky,kz; int a,b,cc; kvec(ik,kx,ky,kz,a,b,cc); double k=std::sqrt(kx*kx+ky*ky+kz*kz); if(k==0 || k>M_PI) continue;
        double kh[3]={kx/k,ky/k,kz/k};
        double ref[3]={0,0,1}; if(std::fabs(kh[2])>0.9){ ref[0]=1; ref[2]=0; }
        double e1[3]={kh[1]*ref[2]-kh[2]*ref[1], kh[2]*ref[0]-kh[0]*ref[2], kh[0]*ref[1]-kh[1]*ref[0]};
        double n1=std::sqrt(e1[0]*e1[0]+e1[1]*e1[1]+e1[2]*e1[2]); for(int m=0;m<3;m++) e1[m]/=n1;
        double e2[3]={kh[1]*e1[2]-kh[2]*e1[1], kh[2]*e1[0]-kh[0]*e1[2], kh[0]*e1[1]-kh[1]*e1[0]};
        double ep_=(e1[i]*e1[j]-e2[i]*e2[j])*sym/std::sqrt(2.0), ex_=(e1[i]*e2[j]+e2[i]*e1[j])*sym/std::sqrt(2.0);
        hp[ik][0]+=ep_*cbuf[ik][0]; hp[ik][1]+=ep_*cbuf[ik][1];
        hx[ik][0]+=ex_*cbuf[ik][0]; hx[ik][1]+=ex_*cbuf[ik][1];
      }
    }
    #pragma omp parallel for
    for(size_t ik=0;ik<NH;ik++){
      double kx,ky,kz; int a,b,cc; kvec(ik,kx,ky,kz,a,b,cc); double k=std::sqrt(kx*kx+ky*ky+kz*kz); if(k==0 || k>M_PI) continue;
      for(int s=0;s<2;s++){
        cplx ph = std::polar(dts/(1+H*std::max(0.,t)), (s==0? 1.0:-1.0)*k*t);
        cplx a1 = ph*cplx(hp[ik][0],hp[ik][1]), a2 = ph*cplx(hx[ik][0],hx[ik][1]);
        Ahp[set][s][ik][0]+=a1.real(); Ahp[set][s][ik][1]+=a1.imag();
        Ahx[set][s][ik][0]+=a2.real(); Ahx[set][s][ik][1]+=a2.imag();
      }
    }
  }
}
// GW shell spectra: sets LL, TT, MIX, FULL(=sum amplitudes)
static void gw_spectra(std::vector<double> out[4]){
  for(int s=0;s<4;s++) out[s].assign(NB,0);
  int nt=omp_get_max_threads(); std::vector<double> buf(nt*4*NB,0);
  #pragma omp parallel
  { int th=omp_get_thread_num();
    #pragma omp for
    for(size_t ik=0;ik<NH;ik++){
      double kx,ky,kz; int a,b,c; kvec(ik,kx,ky,kz,a,b,c); double k=std::sqrt(kx*kx+ky*ky+kz*kz); if(k==0||k>M_PI) continue;
      int bin=(int)std::lround(std::sqrt((double)a*a+(double)b*b+(double)c*c)); if(bin>=NB) continue;
      double wgt=wr2c(c);
      double p[4]={0,0,0,0};
      for(int s=0;s<2;s++){
        cplx sp(0,0), sx(0,0);
        for(int set=0;set<3;set++){
          cplx ap(Ahp[set][s][ik][0],Ahp[set][s][ik][1]), ax(Ahx[set][s][ik][0],Ahx[set][s][ik][1]);
          p[set]+=std::norm(ap)+std::norm(ax); sp+=ap; sx+=ax;
        }
        p[3]+=std::norm(sp)+std::norm(sx);
      }
      for(int s=0;s<4;s++) buf[(th*4+s)*NB+bin]+=wgt*p[s];
    }
  }
  double norm=1.0/((double)NC*(double)NC);
  for(int t=0;t<nt;t++) for(int s=0;s<4;s++) for(int b=0;b<NB;b++) out[s][b]+=buf[(t*4+s)*NB+b]*norm;
}
// ---------- diagnostics ----------
struct TS { double t, fv, K, Etot, Px, fT_v, fT_q, fT_S, rate_wall, rate_brk, rate_sym, ST2; };
static std::vector<TS> ts;
struct Snap { double t, fv; std::vector<double> PLv,PTv,PLq,PTq; double fTv,fTq; };
static std::vector<Snap> snaps;
static double false_vac_frac(double t){
  double s=0;
  #pragma omp parallel for reduction(+:s)
  for(size_t i=0;i<NC;i++) if(Dm[i]-advance(t)>0) s+=1; return s/NC;
}
static void diag(double t, bool snap){
  // assume prims current
  TS d; d.t=t; d.fv=false_vac_frac(t);
  double K=0,Et=0,P=0;
  #pragma omp parallel for reduction(+:K,Et,P)
  for(size_t i=0;i<NC;i++){ double u2=Pux[i]*Pux[i]+Puy[i]*Puy[i]+Puz[i]*Puz[i]; K+=(1+s2e)*Pe[i]*u2; Et+=E[i]; P+=Sx[i]; }
  d.K=K/NC; d.Etot=Et/NC; d.Px=P/NC;
  std::vector<double> PLv,PTv,PLq,PTq,a1,a2;
  fill_v(qr); for(int m=0;m<3;m++) fft_r2c(qr[m],qk[m]); LTspec(qk,PLv,PTv,d.fT_v);
  fill_q(qr); for(int m=0;m<3;m++) fft_r2c(qr[m],qk[m]); LTspec(qk,PLq,PTq,d.fT_q);
  fill_S(qr); for(int m=0;m<3;m++) fft_r2c(qr[m],qk[m]); LTspec(qk,a1,a2,d.fT_S);
  // S_T in real space -> qLr
  projL(qk,qk); for(int m=0;m<3;m++){ fft_c2r(qk[m], qLr[m]);
    #pragma omp parallel for
    for(size_t i=0;i<NC;i++) qLr[m][i]=qr[m][i]-qLr[m][i]; }
  // transverse-momentum generation rate d/dt (1/2)<|S_T|^2> = <S_T . G>, G = -d_j(w u_i u_j)
  double rw=0,rb=0,rs=0,st2=0;
  #pragma omp parallel for collapse(2) reduction(+:rw,rb,rs,st2)
  for(int x=0;x<N;x++) for(int y=0;y<N;y++) for(int z=0;z<N;z++){
    size_t c=IDX(x,y,z); double G[3]={0,0,0};
    for(int j=0;j<3;j++){
      int xp=x,yp=y,zp=z,xm=x,ym=y,zm=z;
      if(j==0){xp=(x+1)%N; xm=(x-1+N)%N;} else if(j==1){yp=(y+1)%N; ym=(y-1+N)%N;} else {zp=(z+1)%N; zm=(z-1+N)%N;}
      size_t ip=IDX(xp,yp,zp), im=IDX(xm,ym,zm);
      double up[3]={Pux[ip],Puy[ip],Puz[ip]}, um[3]={Pux[im],Puy[im],Puz[im]};
      double wp=(1+s2e)*Pe[ip], wm=(1+s2e)*Pe[im];
      for(int i=0;i<3;i++) G[i]-=0.5*(wp*up[i]*up[j]-wm*um[i]*um[j]);
    }
    double r=qLr[0][c]*G[0]+qLr[1][c]*G[1]+qLr[2][c]*G[2];
    double f=Peps[c]/alpha_;
    if(f>0.999) rs+=r; else if(f<0.001) rb+=r; else rw+=r;
    st2+=qLr[0][c]*qLr[0][c]+qLr[1][c]*qLr[1][c]+qLr[2][c]*qLr[2][c];
  }
  d.rate_wall=rw/NC; d.rate_brk=rb/NC; d.rate_sym=rs/NC; d.ST2=st2/NC;
  ts.push_back(d);
  if(snap){ Snap s; s.t=t; s.fv=d.fv; s.PLv=PLv; s.PTv=PTv; s.PLq=PLq; s.PTq=PTq; s.fTv=d.fT_v; s.fTq=d.fT_q; snaps.push_back(s); }
}
// ---------- output ----------
static std::string outfile; static int Nbub; static double Rstar, beta_, t_complete, t_end, Kinit_eps;
static std::vector<double> bx,by,bz,bt;
static void vec_out(FILE*f,const char*name,const std::vector<double>&v,bool comma=true){
  fprintf(f,"\"%s\":[",name); for(size_t i=0;i<v.size();i++) fprintf(f,"%s%.8e",i?",":"",v[i]); fprintf(f,"]%s",comma?",":"");
}
static std::vector<std::pair<double,std::vector<double>>> hist;
static void write_json(double t, int nsteps, double wall, bool final){
  std::string tmp=outfile+".tmp"; FILE*f=fopen(tmp.c_str(),"w"); if(!f) return;
  fprintf(f,"{\"problem\":\"PC-%d\",\"model\":\"constant sound speed hydro\",\"cs2\":%g,\"slow\":%g,\"growth\":%g,\"HR\":%g,",pc,s2e,slow,growth,H*Rstar);
  fprintf(f,"\"N\":%d,\"alpha\":%.6g,\"vw\":%.6g,\"wall_width\":%.4g,\"Nbubbles\":%d,\"Rstar\":%.6g,\"beta\":%.6g,\"t_complete\":%.6g,\"t_end\":%.6g,",N,alpha_,vw,dwall,Nbub,Rstar,beta_,t_complete,t_end);
  fprintf(f,"\"t_now\":%.6g,\"steps\":%d,\"wall_seconds\":%.1f,\"final\":%s,",t,nsteps,wall,final?"true":"false");
  std::vector<double> kb(NB); for(int b=0;b<NB;b++) kb[b]=2*M_PI*b/N; vec_out(f,"k_bins",kb);
  std::vector<double> kR(NB); for(int b=0;b<NB;b++) kR[b]=kb[b]*Rstar; vec_out(f,"kRstar_bins",kR);
  fprintf(f,"\"timeseries_cols\":[\"t\",\"fv\",\"K=<w u^2>\",\"<E>\",\"<Sx>\",\"fT_v\",\"fT_q\",\"fT_S\",\"rate_wall\",\"rate_broken\",\"rate_sym\",\"<S_T^2>\"],\"timeseries\":[");
  for(size_t i=0;i<ts.size();i++){ auto&d=ts[i]; fprintf(f,"%s[%.6g,%.6g,%.8e,%.12e,%.4e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e]",i?",":"",d.t,d.fv,d.K,d.Etot,d.Px,d.fT_v,d.fT_q,d.fT_S,d.rate_wall,d.rate_brk,d.rate_sym,d.ST2); }
  fprintf(f,"],\"snapshots\":[");
  for(size_t i=0;i<snaps.size();i++){ auto&s=snaps[i]; fprintf(f,"%s{\"t\":%.6g,\"t_over_Rstar\":%.6g,\"fv\":%.6g,\"fT_v\":%.6e,\"fT_q\":%.6e,",i?",":"",s.t,s.t/Rstar,s.fv,s.fTv,s.fTq);
    vec_out(f,"PL_v",s.PLv); vec_out(f,"PT_v",s.PTv); vec_out(f,"PL_q",s.PLq); vec_out(f,"PT_q",s.PTq,false); fprintf(f,"}"); }
  fprintf(f,"],");
  std::vector<double> g[4]; gw_spectra(g);
  fprintf(f,"\"gw\":{\"note\":\"shell sums of sum_pol(|A+|^2+|A-|^2), A=int dt e^{+-ikt} Lambda T_ij(k,t), T_ij from q=sqrt(w)gamma v; only |k|<=pi\",");
  vec_out(f,"LL",g[0]); vec_out(f,"TT",g[1]); vec_out(f,"MIX_LT",g[2]); vec_out(f,"FULL",g[3],false); fprintf(f,"},");
  fprintf(f,"\"gw_history\":[");
  for(size_t h=0;h<hist.size();h++){
      fprintf(f,"%s{\"t\":%.8g,",h?",":"",hist[h].first);
      vec_out(f,"FULL",hist[h].second,false);fprintf(f,"}");
  }
  fprintf(f,"],");
  fprintf(f,"\"bubbles\":[");
  for(int i=0;i<Nbub;i++) fprintf(f,"%s[%.4f,%.4f,%.4f,%.4f]",i?",":"",bx[i],by[i],bz[i],bt[i]);
  fprintf(f,"]}\n"); fclose(f); rename(tmp.c_str(), outfile.c_str());
}

int main(int argc,char**argv){
  // args: N alpha vw Nb_target seed tafter_over_Rstar outfile [single]
  if(argc<8){ fprintf(stderr,"usage: N alpha vw Nb seed tafter_Rstar out [single]\n"); return 1; }
  N=atoi(argv[1]); alpha_=atof(argv[2]); vw=atof(argv[3]); int Nbt=atoi(argv[4]); int seed=atoi(argv[5]);
  double tafter=atof(argv[6]); outfile=argv[7]; bool single = argc>8 && std::string(argv[8])=="single";
  double tmax_wall = argc>9? atof(argv[9]) : 1e30; // seconds budget
  if(argc<15)return 2;
  pc=atoi(argv[10]);s2e=atof(argv[11]);cs=std::sqrt(s2e);slow=atof(argv[12]);growth=atof(argv[13]);
  double HR=atof(argv[14]);
  NC=(size_t)N*N*N; NH=(size_t)N*N*(N/2+1); NB=(int)(std::sqrt(3.0)*N/2)+2; dwall=1.0;
  fftw_init_threads(); fftw_plan_with_nthreads(omp_get_max_threads());
  auto A=[&](size_t n){ double*p=(double*)fftw_malloc(n*sizeof(double)); return p; };
  auto AC=[&](){ fftw_complex*p=(fftw_complex*)fftw_malloc(NH*sizeof(fftw_complex)); return p; };
  E=A(NC);Sx=A(NC);Sy=A(NC);Sz=A(NC);E0=A(NC);Sx0=A(NC);Sy0=A(NC);Sz0=A(NC);rE=A(NC);rSx=A(NC);rSy=A(NC);rSz=A(NC);
  Pe=A(NC);Pux=A(NC);Puy=A(NC);Puz=A(NC);Peps=A(NC); Dm=(float*)malloc(NC*sizeof(float)); rbuf=A(NC);
  for(int m=0;m<3;m++){ qr[m]=A(NC); qLr[m]=A(NC); qk[m]=AC(); }
  cbuf=AC(); hp=AC(); hx=AC();
  for(int s=0;s<3;s++) for(int g=0;g<2;g++){ Ahp[s][g]=AC(); Ahx[s][g]=AC(); std::memset(Ahp[s][g],0,NH*sizeof(fftw_complex)); std::memset(Ahx[s][g],0,NH*sizeof(fftw_complex)); }
  pf=fftw_plan_dft_r2c_3d(N,N,N,rbuf,cbuf,FFTW_ESTIMATE); pb=fftw_plan_dft_c2r_3d(N,N,N,cbuf,rbuf,FFTW_ESTIMATE);
  // ---- nucleation history: Gamma(t) V = beta exp(beta t); beta from Nb_target ----
  double L=N;
  std::mt19937_64 rng(seed); std::uniform_real_distribution<double> U01(0,1);
  if(single){ bx={L/2}; by={L/2}; bz={L/2}; bt={0}; beta_=0; }
  else {
    beta_ = vw*std::cbrt(8*M_PI*Nbt)/L;
    std::vector<double> tx(20000),ty(20000),tz(20000); for(size_t i=0;i<tx.size();i++){tx[i]=U01(rng)*L;ty[i]=U01(rng)*L;tz[i]=U01(rng)*L;}
    auto pd=[&](double a,double b){ double d=std::fabs(a-b); return std::min(d,L-d); };
    auto broken=[&](double x,double y,double z,double t){ for(size_t n=0;n<bt.size();n++){ double dx=pd(x,bx[n]),dy=pd(y,by[n]),dz=pd(z,bz[n]); if(std::sqrt(dx*dx+dy*dy+dz*dz)<vw*(t-bt[n])) return true; } return false; };
    double t=-6.0/beta_, dtg=0.01/beta_;
    while(true){
      double lam=beta_*std::exp(beta_*t)*dtg; std::poisson_distribution<int> P(lam); int nn=P(rng);
      for(int i=0;i<nn;i++){ double x=U01(rng)*L,y=U01(rng)*L,z=U01(rng)*L; if(!broken(x,y,z,t)){ bx.push_back(x);by.push_back(y);bz.push_back(z);bt.push_back(t);} }
      t+=dtg;
      if(bt.size()>0 && ((int)std::lround(t/dtg))%20==0){ bool any=false; for(size_t i=0;i<tx.size();i+=1) if(!broken(tx[i],ty[i],tz[i],t)){any=true;break;} if(!any) break; }
    }
    double t0=bt[0]; for(auto&x:bt) x-=t0;
  }
  Nbub=bt.size(); Rstar = single? L : L/std::cbrt((double)Nbub);
  // ---- D(x) ----
  #pragma omp parallel for collapse(2)
  for(int x=0;x<N;x++) for(int y=0;y<N;y++) for(int z=0;z<N;z++){
    double m=1e30; for(int n=0;n<Nbub;n++){ double dx=std::fabs(x+0.5-bx[n]); dx=std::min(dx,L-dx); double dy=std::fabs(y+0.5-by[n]); dy=std::min(dy,L-dy); double dz=std::fabs(z+0.5-bz[n]); dz=std::min(dz,L-dz);
      double v=std::sqrt(dx*dx+dy*dy+dz*dz)+vw*bt[n]; if(v<m) m=v; }
    Dm[IDX(x,y,z)]=(float)m; }
  double Dmax=0; for(size_t i=0;i<NC;i++) Dmax=std::max(Dmax,(double)Dm[i]);
  span=Dmax/vw;H=HR/Rstar;
  double lo=0,hi=3*span;for(int it=0;it<60;it++){double m=(lo+hi)/2;if(advance(m)<Dmax)lo=m;else hi=m;}
  t_complete=hi; t_end = single? tafter : t_complete + tafter*Rstar;
  // ---- initial state: fluid at rest, e_th=1 ----
  double t=-3.0*dwall/vw;
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){ E[i]=1.0+epsfun(Dm[i],t); Sx[i]=Sy[i]=Sz[i]=0; }
  fprintf(stderr,"N=%d alpha=%g vw=%g Nbub=%d Rstar=%g beta=%g t_complete=%g t_end=%g threads=%d\n",N,alpha_,vw,Nbub,Rstar,beta_,t_complete,t_end,omp_get_max_threads());
  double dt=0.25; int gw_every=2, ts_every=std::max(4,N/32);
  // snapshot schedule: false-vacuum fractions + times after completion
  std::vector<double> fv_marks={0.9,0.7,0.5,0.3,0.2,0.1,0.05,0.02,0.01};
  size_t fvi=0; double next_post=t_complete; double wall0=omp_get_wtime(), lastck=wall0;
  int nstep=0;
  while(t<t_end){
    step(t,dt); nstep++;
    if(nstep%gw_every==0){ prims(t); gw_accumulate(t, dt*gw_every); }
    bool snap=false;
    if(!single){
      double fv=false_vac_frac(t);
      if(fvi<fv_marks.size() && fv<=fv_marks[fvi]){ snap=true; while(fvi<fv_marks.size() && fv<=fv_marks[fvi]) fvi++; }
      if(t>=next_post){ snap=true; next_post+=0.25*Rstar; }
    } else if(nstep% (int)(20/dt)==0) snap=true;
    if(snap || nstep%ts_every==0){ prims(t); diag(t,snap);
      auto&d=ts.back(); fprintf(stderr,"step %d t=%.2f fv=%.4f K=%.4e E=%.10f fTv=%.3e fTq=%.3e rates w/b/s=%.2e/%.2e/%.2e wall=%.0fs\n",nstep,t,d.fv,d.K,d.Etot,d.fT_v,d.fT_q,d.rate_wall,d.rate_brk,d.rate_sym,omp_get_wtime()-wall0); }
    double now=omp_get_wtime();
    if(snap){std::vector<double> g[4];gw_spectra(g);hist.push_back({t,g[3]});}
    if(snap || now-lastck>1800){ write_json(t,nstep,now-wall0,false); lastck=now; }
    if(now-wall0>tmax_wall){ fprintf(stderr,"wall budget reached\n"); break; }
  }
  prims(t); diag(t,true); write_json(t,nstep,omp_get_wtime()-wall0,true);
  fprintf(stderr,"done steps=%d wall=%.1f\n",nstep,omp_get_wtime()-wall0);
  return 0;
}
