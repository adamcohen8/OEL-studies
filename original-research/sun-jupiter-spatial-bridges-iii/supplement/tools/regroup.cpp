#include <cmath>
#include <cfenv>
#include <cassert>
#include <limits>
constexpr int N=1499;
extern "C" void verify_rows(const double* const *P,const double* U,const double* r,
                            const double* F,const double* u,double* out){
  static_assert(std::numeric_limits<double>::is_iec559);
  assert(fegetround()==FE_TONEAREST);
  for(int a=0;a<N;a++){
    double s[15]={}, major=0, uncertainty=0, q=0;
    // Sum directly into coefficient bins in reverse column order. No BLAS.
    for(int b=N-1;b>=0;b--){
      double w=0;
      for(int i=3;i>=0;i--){
        double p=P[i][a*N+b];w+=std::abs(p);
        for(int j=0;j<12;j++)s[i+j]+=p*U[12*b+j];
      }
      double rowsum=0;
      for(int j=0;j<12;j++)rowsum+=std::abs(U[12*b+j]);
      major+=w*rowsum;
      uncertainty+=w*r[b];
      q+=F[a*N+b]*u[b];
    }
    double central=0;
    for(double v:s)central+=std::abs(v);
    out[a]=((central+1e-10*major+uncertainty+q)*1.000001+1e-60)/u[a];
  }
}
