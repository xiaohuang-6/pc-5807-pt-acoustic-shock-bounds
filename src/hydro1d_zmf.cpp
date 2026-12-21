// Check zero-momentum-frame relativistic 1D simple wave & sawtooth decay vs exact C_1D = 4, t_sh = 3/(2 k v0), dSg/dt = (1/9) dv^3 / L.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>

static const double s2e = 1.0/3.0;
static const double cs = 1.0/std::sqrt(3.0);

static inline double mc(double a, double b){
  if(a*b <= 0) return 0.0;
  double c = 0.5*(a+b);
  double m = std::min(std::fabs(c), 2.0*std::min(std::fabs(a), std::fabs(b)));
  return c > 0 ? m : -m;
}
static inline void prim_of(double E, double S, double &e, double &u){
  double x = std::fabs(S)/E; if(x > 0.99999999) x = 0.99999999;
  double v = 2.0*x / (1.0 + s2e + std::sqrt((1.0+s2e)*(1.0+s2e) - 4.0*s2e*x*x));
  double g2 = 1.0 / (1.0 - v*v);
  e = E / ((1.0 + s2e)*g2 - s2e);
  u = (S >= 0 ? std::sqrt(g2)*v : -std::sqrt(g2)*v);
}
static inline void flux1(double e, double u, double &FE, double &FS, double &UE, double &US, double &a){
  double g = std::sqrt(1.0 + u*u), w = (1.0 + s2e)*e, p = s2e*e;
  UE = w*g*g - p; US = w*g*u; FE = US; FS = w*u*u + p;
  double v = std::fabs(u)/g; a = (v + cs) / (1.0 + v*cs);
}
static void rhs(int N, double dx, const std::vector<double> &E, const std::vector<double> &S,
                std::vector<double> &rE, std::vector<double> &rS){
  std::vector<double> e(N), u(N), se(N), su(N), fE(N), fS(N);
  for(int i=0;i<N;i++) prim_of(E[i], S[i], e[i], u[i]);
  for(int i=0;i<N;i++){ int im=(i-1+N)%N, ip=(i+1)%N; se[i]=mc(e[i]-e[im],e[ip]-e[i]); su[i]=mc(u[i]-u[im],u[ip]-u[i]); }
  for(int i=0;i<N;i++){
    int ip=(i+1)%N;
    double eL=std::max(1e-12,e[i]+0.5*se[i]), uL=u[i]+0.5*su[i];
    double eR=std::max(1e-12,e[ip]-0.5*se[ip]), uR=u[ip]-0.5*su[ip];
    double FEL,FSL,UEL,USL,aL, FER,FSR,UER,USR,aR;
    flux1(eL,uL,FEL,FSL,UEL,USL,aL); flux1(eR,uR,FER,FSR,UER,USR,aR);
    double a=std::max(aL,aR);
    fE[i]=0.5*(FEL+FER)-0.5*a*(UER-UEL); fS[i]=0.5*(FSL+FSR)-0.5*a*(USR-USL);
  }
  double invdx=1.0/dx;
  for(int i=0;i<N;i++){ int im=(i-1+N)%N; rE[i]=-(fE[i]-fE[im])*invdx; rS[i]=-(fS[i]-fS[im])*invdx; }
}
int main(int argc, char** argv){
  std::string mode = argv[1];
  int N = atoi(argv[2]); double v0 = atof(argv[3]); double tend = atof(argv[4]); int nout = atoi(argv[5]);
  double L=1.0, dx=L/N, k=2.0*M_PI/L, dt=0.35*dx;
  // Find constant boost vb such that <S> = 0 for simple wave!
  auto build = [&](double vb, std::vector<double> &E, std::vector<double> &S){
    E.resize(N); S.resize(N); double Sm=0;
    for(int i=0;i<N;i++){
      double x=(i+0.5)*dx, eta;
      if(mode=="travel") eta = std::atanh(v0)*std::sin(k*x) + vb;
      else if(mode=="saw") eta = 2.0*std::atanh(v0)*(x/L - 0.5) + vb;
      else eta = std::atanh(v0)*std::sin(k*x);
      double v = std::tanh(eta);
      double e = (mode=="stand") ? 1.0 : std::exp((4.0/std::sqrt(3.0))*(eta - vb));
      double g = 1.0/std::sqrt(1.0-v*v), u=g*v, w=(4.0/3.0)*e, p=e/3.0;
      E[i]=w*g*g-p; S[i]=w*g*u; Sm+=S[i]/N;
    }
    return Sm;
  };
  std::vector<double> E, S, E0, S0, rE(N), rS(N);
  double vb = 0.0;
  if(mode != "stand"){
    double lo=-0.5, hi=0.5;
    for(int it=0;it<60;it++){ double m=0.5*(lo+hi); if(build(m,E,S)>0) hi=m; else lo=m; }
    vb = 0.5*(lo+hi);
  }
  double Sm0 = build(vb, E, S);
  double Einit=0, Sg0=0;
  for(int i=0;i<N;i++){ Einit+=E[i]/N; double e,u; prim_of(E[i],S[i],e,u); Sg0+=std::pow(e,0.75)*std::sqrt(1+u*u)/N; }
  printf("# mode=%s N=%d v0=%.4f vb=%.8f Sm0=%.3e Einit=%.10f\n", mode.c_str(), N, v0, vb, Sm0, Einit);
  double t=0, next_out=0, dout=tend/nout;
  while(t <= tend+1e-12){
    if(t >= next_out-1e-12){
      double K=0, Em=0, em=0, Sg=0, vmin=1e9, vmax=-1e9, maxdv=0;
      std::vector<double> es(N), vs(N);
      for(int i=0;i<N;i++){
        double e,u; prim_of(E[i],S[i],e,u); double g=std::sqrt(1+u*u), v=u/g;
        es[i]=e; vs[i]=v; K+=(4.0/3.0)*e*u*u/N; Em+=E[i]/N; em+=e/N; Sg+=std::pow(e,0.75)*g/N;
        vmin=std::min(vmin,v); vmax=std::max(vmax,v);
      }
      double d2=0; for(int i=0;i<N;i++){ double d=(es[i]-em)/em; d2+=d*d/N; int ip=(i+1)%N; maxdv=std::max(maxdv,std::fabs(vs[ip]-vs[i])/dx); }
      double Eac = 0.5*(K + 0.25*em*d2)/Em;
      printf("%.6f %.10e %.10e %.10e %.10e %.6e\n", t, K/Em, Eac, vmax-vmin, Sg-Sg0, maxdv);
      next_out += dout;
    }
    if(t >= tend-1e-12) break;
    double sdt=std::min(dt, tend-t);
    E0=E; S0=S; rhs(N,dx,E,S,rE,rS);
    for(int i=0;i<N;i++){ E[i]+=sdt*rE[i]; S[i]+=sdt*rS[i]; }
    rhs(N,dx,E,S,rE,rS);
    for(int i=0;i<N;i++){ E[i]=0.5*(E0[i]+E[i]+sdt*rE[i]); S[i]=0.5*(S0[i]+S[i]+sdt*rS[i]); }
    t+=sdt;
  }
  return 0;
}
