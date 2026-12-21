// Instrumented diagnostic fork of PC-5807 solve.cpp.
// Keeps identical physics (bag EoS p = e_th/3 - eps, MC limiter, Rusanov flux, SSP-RK2, periodic box, dx=1),
// adds: <e_th>, <(e_th - <e_th>)^2>, E_ac = 0.5*(K + 0.25*<d e_th^2>/<e_th>)/<E>,
//       entropy integral <e_th^(3/4) * gamma>, exact (unbinned) xi_L and xi_T,
//       |<q>|^2 (k=0 mode), max_v, clip_Ep/clip_x counts, configurable dwall & dt, no duplicate final timestamp.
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
static int N; static size_t NC, NH;
static double s2e = 1.0/3.0, alpha_, vw, dwall = 1.0, cs = 1.0/std::sqrt(3.0);
static inline size_t IDX(int x,int y,int z){ return ((size_t)x*N + y)*N + z; }

static double *E,*Sx,*Sy,*Sz,*E0,*Sx0,*Sy0,*Sz0,*rE,*rSx,*rSy,*rSz;
static double *Pe,*Pux,*Puy,*Puz,*Peps,*rbuf,*qr[3];
static float *Dm;
static fftw_complex *cbuf,*qk[3];
static fftw_plan pf;
static long long clip_Ep_tot = 0, clip_x_tot = 0;

static inline double epsfun(double D, double t){ return alpha_*0.5*(1.0+std::tanh((D - vw*t)/dwall)); }

static void prims(double t, bool count_clips=false){
  long long cE=0, cx=0;
  #pragma omp parallel for schedule(static) reduction(+:cE,cx)
  for(size_t i=0;i<NC;i++){
    double ep = epsfun(Dm[i], t); Peps[i]=ep;
    double Ep = E[i]-ep; if(Ep<1e-12){ Ep=1e-12; if(count_clips) cE++; }
    double s2 = Sx[i]*Sx[i]+Sy[i]*Sy[i]+Sz[i]*Sz[i]; double s=std::sqrt(s2);
    double x = s/Ep; if(x>0.999999){ x=0.999999; if(count_clips) cx++; }
    double v = 2*x/(1+s2e+std::sqrt((1+s2e)*(1+s2e)-4*s2e*x*x));
    double g2 = 1.0/(1.0-v*v);
    double e = Ep/((1+s2e)*g2-s2e);
    double gv = std::sqrt(g2)*v; double f = (s>0)? gv/s : 0.0;
    Pe[i]=e; Pux[i]=Sx[i]*f; Puy[i]=Sy[i]*f; Puz[i]=Sz[i]*f;
  }
  if(count_clips){ clip_Ep_tot += cE; clip_x_tot += cx; }
}
static inline double mc(double a,double b){
  if(a*b<=0) return 0.0; double c=0.5*(a+b);
  double m = std::min(std::fabs(c), 2.0*std::min(std::fabs(a),std::fabs(b)));
  return c>0? m : -m;
}
static inline void flux(const double *P, double ep, int n, double *F, double *U, double &a){
  double e=P[0]; double u2=P[1]*P[1]+P[2]*P[2]+P[3]*P[3]; double g=std::sqrt(1.0+u2);
  double w=(1+s2e)*e, p=e*s2e-ep;
  U[0]=w*g*g-p; U[1]=w*g*P[1]; U[2]=w*g*P[2]; U[3]=w*g*P[3];
  double un=P[1+n];
  F[0]=U[1+n]; F[1]=w*P[1]*un; F[2]=w*P[2]*un; F[3]=w*P[3]*un; F[1+n]+=p;
  double v=std::sqrt(u2)/g; a=(v+cs)/(1.0+v*cs);
}
static void rhs(double t){
  prims(t, true);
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
      for(int f=0;f<2;f++){
        int iL=1+f, iR=2+f; double PL[4],PR[4];
        for(int m=0;m<4;m++){ PL[m]=Pv[iL][m]+0.5*sl[iL-1][m]; PR[m]=Pv[iR][m]-0.5*sl[iR-1][m]; }
        double ep=0.5*(Peps[id[iL]]+Peps[id[iR]]);
        double FL[4],FR[4],UL[4],UR[4],aL,aR; flux(PL,ep,n,FL,UL,aL); flux(PR,ep,n,FR,UR,aR);
        double a=std::max(aL,aR); double sg = f? -1.0: 1.0;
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
static inline void kvec(size_t ik, double &kx,double &ky,double &kz, int &nx,int &ny,int &nz){
  int NZ=N/2+1; int z=ik%NZ; size_t r=ik/NZ; int y=r%N; int x=r/N;
  nx = x<=N/2? x : x-N; ny = y<=N/2? y: y-N; nz=z;
  double f=2*M_PI/N; kx=f*nx; ky=f*ny; kz=f*nz;
}
static inline double wr2c(int nz){ return (nz==0 || nz==N/2)? 1.0: 2.0; }
static void fft_r2c(const double *in, fftw_complex *out){
  std::memcpy(rbuf,in,NC*sizeof(double)); fftw_execute_dft_r2c(pf, rbuf, out);
}
static double false_vac_frac(double t){
  double s=0;
  #pragma omp parallel for reduction(+:s)
  for(size_t i=0;i<NC;i++) if(Dm[i]-vw*t>0) s+=1; return s/NC;
}
static void spec_stats(double &sL, double &sT, double &xiL, double &xiT, double &q0){
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){ double s=std::sqrt((1+s2e)*Pe[i]); qr[0][i]=s*Pux[i]; qr[1][i]=s*Puy[i]; qr[2][i]=s*Puz[i]; }
  for(int m=0;m<3;m++) fft_r2c(qr[m], qk[m]);
  double norm = 1.0/((double)NC*(double)NC);
  double L=0, T=0, iL=0, iT=0;
  #pragma omp parallel for reduction(+:L,T,iL,iT)
  for(size_t ik=0;ik<NH;ik++){
    double kx,ky,kz; int a,b,c; kvec(ik,kx,ky,kz,a,b,c); double k2=kx*kx+ky*ky+kz*kz;
    if(k2==0) continue;
    double k=std::sqrt(k2);
    cplx f0(qk[0][ik][0],qk[0][ik][1]), f1(qk[1][ik][0],qk[1][ik][1]), f2(qk[2][ik][0],qk[2][ik][1]);
    double pl=std::norm(kx*f0+ky*f1+kz*f2)/k2;
    double tot=std::norm(f0)+std::norm(f1)+std::norm(f2);
    double pt=std::max(tot-pl,0.0);
    double w=wr2c(c);
    L+=w*pl; T+=w*pt; iL+=w*pl/k; iT+=w*pt/k;
  }
  sL=L*norm; sT=T*norm; xiL=(L>0?iL/L:0); xiT=(T>0?iT/T:0);
  q0=(std::norm(cplx(qk[0][0][0],qk[0][0][1]))+std::norm(cplx(qk[1][0][0],qk[1][0][1]))+std::norm(cplx(qk[2][0][0],qk[2][0][1])))*norm;
}

int main(int argc,char**argv){
  // N alpha vw Nbt seed tafter dt dwall outfile
  if(argc<10){ fprintf(stderr,"usage: N alpha vw Nbt seed tafter dt dwall out\n"); return 1; }
  N=atoi(argv[1]); alpha_=atof(argv[2]); vw=atof(argv[3]); int Nbt=atoi(argv[4]); int seed=atoi(argv[5]);
  double tafter=atof(argv[6]), dt=atof(argv[7]); dwall=atof(argv[8]); std::string outfile=argv[9];
  NC=(size_t)N*N*N; NH=(size_t)N*N*(N/2+1);
  fftw_init_threads(); fftw_plan_with_nthreads(omp_get_max_threads());
  auto A=[&](size_t n){ return (double*)fftw_malloc(n*sizeof(double)); };
  auto AC=[&](){ return (fftw_complex*)fftw_malloc(NH*sizeof(fftw_complex)); };
  E=A(NC);Sx=A(NC);Sy=A(NC);Sz=A(NC);E0=A(NC);Sx0=A(NC);Sy0=A(NC);Sz0=A(NC);rE=A(NC);rSx=A(NC);rSy=A(NC);rSz=A(NC);
  Pe=A(NC);Pux=A(NC);Puy=A(NC);Puz=A(NC);Peps=A(NC); Dm=(float*)malloc(NC*sizeof(float)); rbuf=A(NC);
  for(int m=0;m<3;m++){ qr[m]=A(NC); qk[m]=AC(); }
  cbuf=AC();
  pf=fftw_plan_dft_r2c_3d(N,N,N,rbuf,cbuf,FFTW_ESTIMATE);
  // Nucleation identical to solve.cpp
  double L=N;
  std::vector<double> bx,by,bz,bt;
  std::mt19937_64 rng(seed); std::uniform_real_distribution<double> U01(0,1);
  double beta_ = vw*std::cbrt(8*M_PI*Nbt)/L;
  std::vector<double> tx(20000),ty(20000),tz(20000);
  for(size_t i=0;i<tx.size();i++){tx[i]=U01(rng)*L;ty[i]=U01(rng)*L;tz[i]=U01(rng)*L;}
  auto pd=[&](double a,double b){ double d=std::fabs(a-b); return std::min(d,L-d); };
  auto broken=[&](double x,double y,double z,double t){ for(size_t n=0;n<bt.size();n++){ double dx=pd(x,bx[n]),dy=pd(y,by[n]),dz=pd(z,bz[n]); if(std::sqrt(dx*dx+dy*dy+dz*dz)<vw*(t-bt[n])) return true; } return false; };
  double tn=-6.0/beta_, dtg=0.01/beta_;
  while(true){
    double lam=beta_*std::exp(beta_*tn)*dtg; std::poisson_distribution<int> P(lam); int nn=P(rng);
    for(int i=0;i<nn;i++){ double x=U01(rng)*L,y=U01(rng)*L,z=U01(rng)*L; if(!broken(x,y,z,tn)){ bx.push_back(x);by.push_back(y);bz.push_back(z);bt.push_back(tn);} }
    tn+=dtg;
    if(bt.size()>0 && ((int)std::lround(tn/dtg))%20==0){ bool any=false; for(size_t i=0;i<tx.size();i++) if(!broken(tx[i],ty[i],tz[i],tn)){any=true;break;} if(!any) break; }
  }
  double t0=bt[0]; for(auto&x:bt) x-=t0;
  int Nbub=bt.size(); double Rstar = L/std::cbrt((double)Nbub);
  #pragma omp parallel for collapse(2)
  for(int x=0;x<N;x++) for(int y=0;y<N;y++) for(int z=0;z<N;z++){
    double m=1e30; for(int n=0;n<Nbub;n++){
      double dx=std::fabs(x+0.5-bx[n]); dx=std::min(dx,L-dx);
      double dy=std::fabs(y+0.5-by[n]); dy=std::min(dy,L-dy);
      double dz=std::fabs(z+0.5-bz[n]); dz=std::min(dz,L-dz);
      double v=std::sqrt(dx*dx+dy*dy+dz*dz)+vw*bt[n]; if(v<m) m=v;
    }
    Dm[IDX(x,y,z)]=(float)m;
  }
  double Dmax=0; for(size_t i=0;i<NC;i++) Dmax=std::max(Dmax,(double)Dm[i]);
  double t_complete = Dmax/vw, t_end = t_complete + tafter*Rstar;
  double t = -3.0*dwall/vw;
  #pragma omp parallel for
  for(size_t i=0;i<NC;i++){ E[i]=1.0+epsfun(Dm[i],t); Sx[i]=Sy[i]=Sz[i]=0; }
  FILE *f = fopen(outfile.c_str(), "w");
  fprintf(f, "{\"N\":%d,\"alpha\":%.10g,\"vw\":%.10g,\"Nbt\":%d,\"Nbub\":%d,\"seed\":%d,\"Rstar\":%.10g,\"beta\":%.10g,\"dt\":%.10g,\"dwall\":%.10g,\"t_complete\":%.10g,\"t_end\":%.10g,\"rows\":[",
          N, alpha_, vw, Nbt, Nbub, seed, Rstar, beta_, dt, dwall, t_complete, t_end);
  int diag_every = std::max(1, (int)std::lround(0.2*Rstar/dt));
  int nstep = 0; bool first = true; double last_t = -1e30;
  double wall0 = omp_get_wtime();
  auto log_row = [&](double cur_t){
    if(std::fabs(cur_t - last_t) < 1e-12) return;
    last_t = cur_t;
    prims(cur_t, false);
    double fv = false_vac_frac(cur_t);
    double K=0, Et=0, em=0, Sg=0, maxv=0;
    #pragma omp parallel for reduction(+:K,Et,em,Sg) reduction(max:maxv)
    for(size_t i=0;i<NC;i++){
      double u2=Pux[i]*Pux[i]+Puy[i]*Puy[i]+Puz[i]*Puz[i];
      double g=std::sqrt(1.0+u2), v=std::sqrt(u2)/g;
      K+=(1+s2e)*Pe[i]*u2; Et+=E[i]; em+=Pe[i]; Sg+=std::pow(Pe[i],0.75)*g;
      if(v>maxv) maxv=v;
    }
    K/=NC; Et/=NC; em/=NC; Sg/=NC;
    double de2=0;
    #pragma omp parallel for reduction(+:de2)
    for(size_t i=0;i<NC;i++){ double d=(Pe[i]-em)/em; de2+=d*d; }
    de2/=NC;
    double sL,sT,xiL,xiT,q0; spec_stats(sL,sT,xiL,xiT,q0);
    double U_pot = 0.25*em*de2/Et;
    double Eac = 0.5*(K/Et + U_pot);
    fprintf(f, "%s[%.8g,%.8g,%.10e,%.10e,%.10e,%.12e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e]",
            first?"":",", cur_t, fv, K/Et, U_pot, Eac, Et, Sg, sL, sT, xiL, xiT, q0);
    first=false;
  };
  while(t < t_end){
    step(t, dt); nstep++;
    if(nstep % diag_every == 0) log_row(t);
  }
  log_row(t);
  fprintf(f, "],\"cols\":[\"t\",\"fv\",\"K\",\"Upot\",\"Eac\",\"Etot\",\"Sg\",\"sL\",\"sT\",\"xiL\",\"xiT\",\"q0\"],\"steps\":%d,\"wall_s\":%.2f,\"clip_Ep\":%lld,\"clip_x\":%lld}\n",
          nstep, omp_get_wtime()-wall0, clip_Ep_tot, clip_x_tot);
  fclose(f);
  fprintf(stderr, "done N=%d a=%g vw=%g Nbt=%d seed=%d dwall=%g steps=%d wall=%.2fs clip=%lld/%lld\n",
          N, alpha_, vw, Nbt, seed, dwall, nstep, omp_get_wtime()-wall0, clip_Ep_tot, clip_x_tot);
  return 0;
}
