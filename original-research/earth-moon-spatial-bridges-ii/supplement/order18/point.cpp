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
 IOdeSolver solver(field,24); solver.setAbsoluteTolerance(1e-18); solver.setRelativeTolerance(1e-18);
 ICoordinateSection section(7,1);
 IPoincareMap pm(solver,section,capd::poincare::PlusMinus);
 IVector u(7);u.clear();
 for(int i:{0,4,6}) {
   if(fesetround(FE_TONEAREST)!=0)return 1;
   double x,r;if(!(cin>>x>>r)||r<0)return 2;
   cout<<hexfloat<<"input"<<i<<" "<<x<<" "<<r<<"\n";
   u[i]=I(x)+I(-r,r);
 }
 C1Rect2Set s(u);IMatrix J(7,7);I dt;
 IVector p=pm(s,J,dt);
 auto Q=pm.computeDP(p,J);
 cout<<hexfloat;
 auto show=[](I v){cout<<" "<<v.leftBound()<<" "<<v.rightBound()<<"\n";};
 cout<<"time";show(dt);
 for(int i=0;i<7;i++){
    cout<<i;show(p[i]);
    for(int j=0;j<7;j++){
        cout<<i<<j;show(Q[i][j]);
}}}
