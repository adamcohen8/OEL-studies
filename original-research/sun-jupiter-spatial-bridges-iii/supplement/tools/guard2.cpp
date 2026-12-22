// Validated Taylor evaluation of the pinned field (see the accompanying methods).
#include <mpfr.h>
#ifdef NDEBUG
#error Assertions are part of the verifier
#endif
#include <limits>
#include <cfenv>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <iomanip>
#include <cmath>
#include <cassert>
#include <thread>
#include <atomic>
using namespace std;
constexpr int prec=216;
constexpr double U=1.00000000000001;
double up(double x){return x*U+1e-290;}
struct Hi{
 mpfr_t x;
 Hi(){mpfr_init2(x,prec);mpfr_set_zero(x,1);}
 Hi(double v){mpfr_init2(x,prec);mpfr_set_d(x,v,MPFR_RNDN);}
 Hi(const Hi &a){mpfr_init2(x,prec);mpfr_set(x,a.x,MPFR_RNDN);}
 Hi& operator=(const Hi&a){mpfr_set(x,a.x,MPFR_RNDN);return *this;}
 ~Hi(){mpfr_clear(x);}
 double d()const{return mpfr_get_d(x,MPFR_RNDN);}
};
struct Lo{
 double x;
 Lo(double v=0):x(v){}
 double d()const{return x;}
};
template<class T>struct Ball{
 T x;double r;
 static constexpr double eps=is_same_v<T,Hi>?0x1p-214:0x1p-51;
 Ball(double v=0):x(v),r(0){}
 double d()const{return x.d();}
 double mag()const{return up(abs(d())+r);}
 void widen(double u){r=up(r+u);}
 void input(string s){
   if constexpr(is_same_v<T,Hi>){assert(!mpfr_set_str(x.x,s.c_str(),10,MPFR_RNDN));r=up(eps*abs(d()));}
   else {Hi a;assert(!mpfr_set_str(a.x,s.c_str(),10,MPFR_RNDN));x.x=a.d();r=up(eps*abs(d()));}
 }
 void dump(ostream&os)const{
    if constexpr(is_same_v<T,Hi>){char buf[160];mpfr_snprintf(buf,160,"%.72Re",x.x);os<<buf;}
    else os<<d();
    os<<" "<<up(r+eps*abs(d()))<<" ";
 }
 friend Ball operator+(const Ball&a,const Ball&b){
   Ball o;if constexpr(is_same_v<T,Hi>)mpfr_add(o.x.x,a.x.x,b.x.x,MPFR_RNDN);else o.x.x=a.x.x+b.x.x;
   o.r=up(a.r+b.r+eps*abs(o.d()));return o;
 }
 friend Ball operator-(const Ball&a){
   Ball o;if constexpr(is_same_v<T,Hi>)mpfr_neg(o.x.x,a.x.x,MPFR_RNDN);else o.x.x=-a.x.x;
   o.r=a.r;return o;
 }
 friend Ball operator-(const Ball&a,const Ball&b){return a+(-b);}
 friend Ball operator*(const Ball&a,const Ball&b){
   Ball o;if constexpr(is_same_v<T,Hi>)mpfr_mul(o.x.x,a.x.x,b.x.x,MPFR_RNDN);else o.x.x=a.x.x*b.x.x;
   o.r=up(a.r*(abs(b.d())+b.r)+b.r*abs(a.d())+eps*abs(o.d()));return o;
 }
 friend Ball inv(const Ball&a){
   Ball o;double low=abs(a.d())*(1-1e-15)-a.r;if(!(low>0))throw 1;
   if constexpr(is_same_v<T,Hi>)mpfr_ui_div(o.x.x,1,a.x.x,MPFR_RNDN);else o.x.x=1/a.x.x;
   o.r=up(abs(o.d())*(a.r/low+eps));return o;
 }
 friend Ball sqrti(const Ball&a){
   Ball o;double low=a.d()*(1-1e-15)-a.r;if(!(low>0))throw 1;
   if constexpr(is_same_v<T,Hi>)mpfr_sqrt(o.x.x,a.x.x,MPFR_RNDN);else o.x.x=sqrt(a.x.x);
   o.r=up(a.r/(sqrt(low)+abs(o.d()))+eps*abs(o.d()));return o;
 }
};
constexpr int n=6;
template<class T,int k>struct Jet{
 static constexpr int m=k==0?1:(k==1?7:28);
 using B=Ball<T>;array<B,m>a;
 Jet(double v=0){a[0]=v;}
 Jet(const B&b){a[0]=b;}
 double d()const{return a[0].d();}
 friend Jet operator+(const Jet&x,const Jet&y){Jet o;for(int i=0;i<m;i++)o.a[i]=x.a[i]+y.a[i];return o;}
 friend Jet operator-(const Jet&x,const Jet&y){Jet o;for(int i=0;i<m;i++)o.a[i]=x.a[i]-y.a[i];return o;}
 friend Jet operator*(const Jet&x,const Jet&y){
    Jet o;auto &a=x.a,&b=y.a;auto &p=o.a;p[0]=a[0]*b[0];
    if constexpr(k>0)for(int i=1;i<=6;i++)p[i]=a[i]*b[0]+a[0]*b[i];
    if constexpr(k>1){int l=7;for(int i=1;i<=6;i++)for(int j=1;j<=i;j++,l++)
      p[l]=a[l]*b[0]+a[0]*b[l]+a[i]*b[j]+a[j]*b[i];}
    return o;
 }
 friend Jet operator*(const Jet&x,const B&b){Jet o;for(int i=0;i<m;i++)o.a[i]=x.a[i]*b;return o;}
 friend Jet fun(const Jet&x,B f,B g,B h){
    Jet o(f);
    if constexpr(k>0)for(int i=1;i<=6;i++)o.a[i]=g*x.a[i];
    if constexpr(k>1){int l=7;for(int i=1;i<=6;i++)for(int j=1;j<=i;j++,l++)
      o.a[l]=g*x.a[l]+h*x.a[i]*x.a[j];}
    return o;
 }
 friend Jet inv(const Jet&x){auto v=inv(x.a[0]);return fun(x,v,-v*v,B(2)*v*v*v);}
 friend Jet pow3(const Jet&x){auto v=inv(x.a[0]),g=v*inv(sqrti(x.a[0]));return fun(x,g,B(-1.5)*v*g,B(3.75)*g*v*v);}
};
using B0=Ball<Lo>;
// Polynomial on the closed unit disk, with residual bound (including
// coefficient errors). The second bound includes the input tube.
template<int d> struct Poly{
 double a[d+1]{}, r=0, e=0,lo=0, linear=0, quadratic=0;
 Poly(double x=0){a[0]=x;}
 Poly(B0 v){a[0]=v.d();r=e=v.r;}
 double cubic()const{double m=0;for(int j=3;j<=d;j++)m+=abs(a[j]);return up(m);}
 double above()const{double m=0;for(int j=2;j<=d;j++)m+=abs(a[j]);return up(m);}
 double high()const{double m=abs(linear)+abs(quadratic);for(int j=1;j<=d;j++)m+=abs(a[j]);return up(m);}
 double mag()const{double m=abs(lo)+abs(linear)+abs(quadratic);for(double v:a)m+=abs(v);return up(m);}
 double d0()const{return a[0];}
 B0 ref()const{B0 v(a[0]);v.r=abs(lo)+abs(linear)+abs(quadratic);for(int j=1;j<=d;j++)v.r+=abs(a[j]);v.r=up(v.r+e);return v;}
 friend Poly operator-(Poly x){for(double &v:x.a)v=-v;x.lo=-x.lo;x.linear=-x.linear;x.quadratic=-x.quadratic;return x;}
 friend Poly operator+(const Poly&x,const Poly&y){
    Poly p;
    double h=x.a[0]+y.a[0],b=h-x.a[0];
    double v=((x.a[0]-(h-b))+(y.a[0]-b))+(x.lo+y.lo);
    p.a[0]=h+v;double t=p.a[0]-h;
    p.lo=(h-(p.a[0]-t))+(v-t);
    for(int j=1;j<=d;j++)p.a[j]=x.a[j]+y.a[j];
    double err=6e-16*(p.high()+abs(x.lo)+abs(y.lo)+abs(v))+1e-30*(abs(h)+abs(x.a[0])+abs(y.a[0]));
    if constexpr(d==11){
      double a=x.a[1],c=y.a[1],z=p.a[1],k=z-a;
      double w=((a-(z-k))+(c-k))+(x.linear+y.linear);
      p.a[1]=z+w;double u=p.a[1]-z;
      p.linear=(z-(p.a[1]-u))+(w-u);
      double g=x.a[2],j=y.a[2],q=p.a[2],v2=q-g;
      double e2=((g-(q-v2))+(j-v2))+(x.quadratic+y.quadratic);
      p.a[2]=q+e2;double t2=p.a[2]-q;
      p.quadratic=(q-(p.a[2]-t2))+(e2-t2);
      err=3e-15*(abs(x.quadratic)+abs(y.quadratic)+abs(e2))+6e-16*(p.cubic()+abs(x.lo)+abs(y.lo)+abs(v))
        +3e-15*(abs(x.linear)+abs(y.linear)+abs(w))+1e-29*(x.mag()+y.mag());
    }
    p.r=up(x.r+y.r+err);p.e=up(x.e+y.e+err);return p;
 }
 friend Poly operator-(const Poly&x,const Poly&y){return x+(-y);}
 friend Poly operator*(const Poly&x,const Poly&y){
    Poly p;double m=x.mag(),l=y.mag(),tail=0,t=0;
    double h=x.a[0]*y.a[0];
    double v=fma(x.a[0],y.a[0],-h)+x.lo*y.a[0]+x.a[0]*y.lo;
    p.a[0]=h+v;double b=p.a[0]-h;
    p.lo=(h-(p.a[0]-b))+(v-b);
    for(int j=0;j<=d;j++){
      for(int k=j?0:1;k<=d-j;k++)p.a[k+j]+=x.a[j]*y.a[k];
      tail+=abs(x.a[j])*t;t+=abs(y.a[d-j]);
    }
    if constexpr(d!=11)tail+=8.e-15*(x.high()*l+y.high()*m+abs(x.lo)*l+abs(y.lo)*m)+1e-29*m*l
        +abs(x.lo)*y.high()+abs(y.lo)*x.high()+abs(x.lo*y.lo);
    if constexpr(d==11){
      double a=x.a[1]*y.a[0],c=x.a[0]*y.a[1],z=a+c,k=z-a;
      double w=((a-(z-k))+(c-k))+(fma(x.a[1],y.a[0],-a)+fma(x.a[0],y.a[1],-c))
        +x.linear*y.a[0]+x.a[0]*y.linear+x.lo*y.a[1]+x.a[1]*y.lo;
      p.a[1]=z+w;double u=p.a[1]-z;
      p.linear=(z-(p.a[1]-u))+(w-u);
      double h2=x.a[2]*y.a[0], s2=fma(x.a[2],y.a[0],-h2);
      for(int j=1;j>=0;j--){
        double prod=x.a[j]*y.a[2-j],sum=h2+prod,carry=sum-h2;
        s2+=((h2-(sum-carry))+(prod-carry))+fma(x.a[j],y.a[2-j],-prod);
        h2=sum;
      }
      s2+=x.a[0]*y.quadratic+x.quadratic*y.a[0]+x.lo*y.a[2]+y.lo*x.a[2]
         +x.a[1]*y.linear+x.linear*y.a[1];
      p.a[2]=h2+s2;double t2=p.a[2]-h2;
      p.quadratic=(h2-(p.a[2]-t2))+(s2-t2);
      double lx=abs(x.lo)+abs(x.linear)+abs(x.quadratic);
      double ly=abs(y.lo)+abs(y.linear)+abs(y.quadratic);
      tail+=8e-15*(x.cubic()*l+y.cubic()*m+x.above()*y.high()+x.high()*y.above())
        +5e-14*(lx*l+ly*m)+2e-28*m*l+lx*ly
        +abs(x.lo)*y.cubic()+abs(y.lo)*x.cubic()
        +abs(x.linear)*y.above()+abs(y.linear)*x.above()
        +abs(x.quadratic)*y.high()+abs(y.quadratic)*x.high();
    }
    p.r=up(tail+x.r*(l+y.r)+m*y.r);p.e=up(tail+x.e*(l+y.e)+m*y.e);
    return p;
 }
 // Validate inverse via scalar residual at the polynomial.
 friend Poly inv(const Poly&x){
    Poly p(1/x.a[0]);p.lo=(fma(-x.a[0],p.a[0],1.)-x.lo*p.a[0])/x.a[0];
    for(int i=1;i<=d;i++){
      double s=0;for(int j=1;j<=i;j++)s+=x.a[j]*p.a[i-j];
      p.a[i]=-s*p.a[0];
    }
    Poly h=Poly(1)-x*p;
    if constexpr(d==11){p.linear=(h.a[1]+h.linear)/x.a[0];h=Poly(1)-x*p;p.quadratic=(h.a[2]+h.quadratic)/x.a[0];h=Poly(1)-x*p;}
    auto v=x.ref(); double lo=abs(v.d())*(1-1.e-14)-v.r;if(!(lo>0))throw 4;
    p.r=up((h.mag()+h.r)/lo);p.e=up((h.mag()+h.e)/lo);return p;
 }
 friend Poly sqrti(const Poly&x){
    auto v=x.ref();double lo=v.d()*(1-1.e-14)-v.r;if(!(lo>0))throw 5;
    Poly p(sqrt(x.a[0]));p.lo=(fma(-p.a[0],p.a[0],x.a[0])+x.lo)/(2*p.a[0]);
    for(int i=1;i<=d;i++){
      double s=x.a[i];for(int j=1;j<i;j++)s-=p.a[j]*p.a[i-j];
      p.a[i]=s/(2*p.a[0]);
    }
    auto b=p.ref();double low=b.d()*(1-1.e-14)-b.r;
    if(!(low>0))throw 6;
    Poly h=x-p*p;
    if constexpr(d==11){p.linear=(h.a[1]+h.linear)/(2*p.a[0]);h=x-p*p;p.quadratic=(h.a[2]+h.quadratic)/(2*p.a[0]);h=x-p*p;}
    // Validate the denominator bound again after all coefficient corrections.
    auto corrected=p.ref();
    assert(low<=corrected.d()*(1-3.e-15)-corrected.r);
    double f=sqrt(lo)+low;
    p.r=up((h.mag()+h.r)/f);p.e=up((h.mag()+h.e)/f);return p;
 }
 void dump(ostream&out)const{
    for(double z:a)out<<z<<' ';
    out<<lo<<' '<<up(r+abs(linear)+abs(quadratic))<<' '<<up(e+abs(linear)+abs(quadratic))<<' ';
 }
};
constexpr int degree=11;
using C=Poly<degree>;
using V=Poly<5>;
V small(const C &a){
 V b;b.a[0]=a.a[0];b.a[1]=a.a[1];
 b.a[2]=a.a[2];b.a[3]=a.a[3];b.a[4]=a.a[4];b.a[5]=a.a[5];double r=abs(a.lo)+abs(a.linear)+abs(a.quadratic);for(int i=6;i<=degree;i++)r+=abs(a.a[i]);
 b.e=b.r=up(r+a.e);return b;
}
struct Family{
 using B=C;
 C x;array<V,6> g;
 Family(double v=0):x(v){}
 Family(const C&b):x(b){}
 friend Family operator+(const Family&a,const Family&b){
    Family h(a.x+b.x);for(int i=0;i<6;i++)h.g[i]=a.g[i]+b.g[i];return h;
 }
 friend Family operator-(const Family&a,const Family&b){
    Family h(a.x-b.x);for(int i=0;i<6;i++)h.g[i]=a.g[i]-b.g[i];return h;
 }
 friend Family operator*(const Family&a,const Family&b){
    Family h(a.x*b.x);V u=small(a.x),v=small(b.x);
    for(int i=0;i<6;i++)h.g[i]=a.g[i]*v+u*b.g[i];return h;
 }
 friend Family operator*(const Family&a,const C&b){
    Family h(a.x*b);V v=small(b);
    for(int i=0;i<6;i++)h.g[i]=a.g[i]*v;return h;
 }
 friend Family chain(const Family&a,const C&f,const V&g){
    Family h(f);for(int i=0;i<6;i++)h.g[i]=a.g[i]*g;return h;
 }
 friend Family inv(const Family&a){auto u=inv(a.x);auto v=small(u);return chain(a,u,-v*v);}
 friend Family pow3(const Family&a){auto u=inv(a.x),v=u*inv(sqrti(a.x));return chain(a,v,V(-1.5)*small(u)*small(v));}
};
template<class J>using State=array<J,6>;
template<class J>struct Series{
 using B=typename J::B;
 vector<State<J>> v;
 vector<J> q[2],f[2],s[2];
 J iq[2];
 Series(int N):v(N+1){for(int i=0;i<2;i++){q[i].resize(N);f[i].resize(N);s[i].resize(N);}}
 void compute(State<J> y,B mu,B dt,int N){
   v[0]=y;
   for(int i=0;i<N;i++){
    auto &a=v[i];auto &p=v[i+1];
    for(int j=0;j<3;j++)p[j]=a[j+3];
    p[3]=a[0]+a[4]*B(2);p[4]=a[1]-a[3]*B(2);p[5]=J();
    for(int l=0;l<2;l++){
     s[l][i]=i?a[0]:a[0]+J(mu-B(l));
     auto &u=s[l];auto &r=q[l];auto &w=f[l];
     J rr;
     for(int j=0;j<=i/2;j++){
       int k=i-j;auto b=u[j]*u[k]+v[j][1]*v[k][1]+v[j][2]*v[k][2];
       rr=rr+(j==k?b:b*B(2));
     }
     r[i]=rr;
     if(!i){
       B0 chk;
       if constexpr(is_same_v<J,Family>)chk=rr.x.ref();else chk=rr.a[0];
       if(!(chk.d()*(1-1e-14)>chk.r+1e-20))throw 1;
     }
     if(!i){iq[l]=inv(rr);w[i]=pow3(rr)*(l?mu:B(1)-mu);}
     else{
       J h;
       for(int j=1;j<=i;j++)h=h+(r[j]*w[i-j])*B(-i-.5*j);
       w[i]=(h*iq[l])*inv(B(i));
     }
     for(int j=0;j<=i;j++){
       p[3]=p[3]-w[j]*u[i-j];
       for(int k=1;k<3;k++)p[3+k]=p[3+k]-w[j]*v[i-j][k];
     }
    }
    auto d=dt*inv(B(i+1));for(auto &z:p)z=z*d;
   }
 }
};
C readpoly(istream&in){
 C p; for(double &z:p.a)in>>z;
 in>>p.e;assert(in&&p.e>=0);return p;
}
void run(istream&in,ostream&out,int N,double rate){
 using L=Jet<Lo,1>;
 B0 mu;mu.input("0.0009536838668553725");
 C exactMu(mu.d());exactMu.lo=-1.4015343199389464e-20;exactMu.r=exactMu.e=1e-34;
 C dt=readpoly(in)*inv(C(250)),done;
 State<Family> y;
 for(int i=0;i<6;i++){y[i].x=readpoly(in);y[i].g[i]=V(1);}
 Series<L> rough(N);Series<Family> series(N);
 int steps=0,reject=0;string labels;
 while(true){
    double x=y[0].x.a[0]+mu.d(),d=hypot(y[1].x.a[0],y[2].x.a[0]);
    double r=min(hypot(x,d),hypot(x-1,d)),speed=hypot(y[3].x.a[0],hypot(y[4].x.a[0],y[5].x.a[0]));
    double h=rate*r/(speed+r+sqrt(mu.d()/r));assert(h>1e-10 && ++steps<20000);
    bool final=false;
    while(true){
      final=dt.a[0]-done.a[0]<=h;
      C step=final?dt-done:C(h);
      assert(step.a[0]>0);
      State<L> z,box;
      for(int i=0;i<6;i++){
        z[i].a[0]=y[i].x.ref();for(int j=0;j<6;j++)z[i].a[j+1]=y[i].g[j].ref();
      }
      box=z;bool ok=false;
      try{
       for(int it=0;it<24;it++){
         rough.compute(box,mu,step.ref(),1);
         ok=true;
         for(int i=0;i<6;i++)for(int j=0;j<L::m;j++){
            double req=up(z[i].a[j].r+rough.v[1][i].a[j].mag());
            if(!(req<box[i].a[j].r)){box[i].a[j].r=up(1.15*req+1e-110);ok=false;}
         }
         if(ok)break;
       }
      }catch(int){ok=false;}
      if(!ok){h*=.5;if(++reject>50)throw 7;continue;}
      auto zc=box[2].a[0],vc=box[5].a[0];
      double mz=abs(zc.d())*(1-1e-13)-zc.r,mv=abs(vc.d())*(1-1e-13)-vc.r;
      labels+=max(mz,mv)>1e-10?char('0'+(mz>mv?(zc.d()>0?1:3):(vc.d()>0?0:2))):'?';
      rough.compute(box,mu,step.ref(),N);
      series.compute(y,exactMu,step,N-1);
      for(int i=0;i<6;i++){
        auto p=series.v[N-1][i];
        for(int j=N-2;j>=0;j--)p=p+series.v[j][i];
        auto &a=rough.v[N][i].a;
        p.x.r=up(p.x.r+a[0].mag());p.x.e=up(p.x.e+a[0].mag());
        if(!(p.x.e<1))throw 8;
        for(int j=0;j<6;j++){auto &u=p.g[j];u.r=u.e=up(u.e+a[j+1].mag()+abs(u.lo));u.lo=0;}
        y[i]=p;
      }
      if(!final)done=done+step;
      break;
    }
    if(final)break;
 }
 series.compute(y,exactMu,inv(C(250)),1);
 out<<labels<<" ";
 for(int i=0;i<6;i++){
    y[i].x.dump(out);
    for(auto &u:y[i].g)u.dump(out);
    small(series.v[1][i].x).dump(out);
 }
 out<<"\n";
}
int main(int argc,char**argv){
 static_assert(numeric_limits<double>::is_iec559);
 assert(argc==4&&fegetround()==FE_TONEAREST);
 int N=atoi(argv[1]),jobs=atoi(argv[3]);double rate=atof(argv[2]);
 assert(N>=5&&jobs>0&&rate>0);
 string row;vector<string> src;while(getline(cin,row))src.push_back(row);
 vector<string> res(src.size());atomic<int> next{0};vector<thread> th;
 for(int i=0;i<jobs;i++)th.emplace_back([&](){
   for(;;){
     int j=next++;if(j>=src.size())break;
     istringstream in(src[j]);ostringstream out;out<<setprecision(18);
     try{run(in,out,N,rate);}catch(int e){cerr<<"failed "<<j<<" "<<e<<"\n";out<<"error\n";}
     res[j]=out.str();
   }
 });
 for(auto&t:th)t.join();for(auto&s:res)cout<<s;
}
