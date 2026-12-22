#include "capd/capdlib.h"
#include <iostream>
#include <cfenv>
#include <iomanip>
using namespace capd;
using namespace std;
using I=interval;
// Adapt the paper's CAPD verifier field to differentiate in mass and use a y-section.
int main(int argc,char **argv) {
 int deg=argc>1?stoi(argv[1]):3;
 string r1="((x+mu)^2+y^2+z^2)",r2="((x-1+mu)^2+y^2+z^2)";
 string a="((1-mu)/("+r1+"*sqrt("+r1+")))", b="(mu/("+r2+"*sqrt("+r2+")))";
 string expr="var:x,y,z,u,v,w,mu;fun:u,v,w,2*v+x-"+a+"*(x+mu)-"+b+"*(x-1+mu),-2*u+y-("+a+"+"+b+")*y,-("+a+"+"+b+")*z,0;";
 IMap field(expr,deg);
 ICnOdeSolver solver(field,argc>2?stoi(argv[2]):15); solver.setAbsoluteTolerance(2e-14); solver.setRelativeTolerance(2e-14);
 ICoordinateSection section(7,1);
 ICnPoincareMap pm(solver,section,capd::poincare::PlusMinus);
 IVector u(7);u.clear();
 for(int i:{0,4,6}) {
   if(fesetround(FE_TONEAREST)!=0)return 1;
   double x,r;if(!(cin>>x>>r)||r<0)return 2;
   cout<<hexfloat<<"input"<<i<<" "<<x<<" "<<r<<"\n";
   u[i]=I(x)+I(-r,r);
 }
 CnRect2Set s(u,deg);IJet J(7,deg);I dt;
 IVector p=pm(s,J,dt);
 auto Q=pm.computeDP(J);
 cout<<hexfloat;
 auto show=[](I v){cout<<" "<<v.leftBound()<<" "<<v.rightBound()<<"\n";};
 cout<<"time";show(dt);
 for(int i=0;i<7;i++){
    cout<<i;show(p[i]);
    for(int j=0;j<7;j++){
        cout<<i<<j;show(Q(i,j));
        for(int k=j;k<7;k++){
           cout<<i<<j<<k;show(Q(i,j,k));
           if(deg>2)for(int l=k;l<7;l++){
              cout<<i<<j<<k<<l;show(Q(i,j,k,l));
           }
        }
    }
 }
}
