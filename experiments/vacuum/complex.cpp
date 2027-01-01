// Independent four-corner Goursat solver in the complex Ernst potential.
// Common physical time on all segments. No moving-frame transport is used.
#include <complex>
#include <vector>
#include <cassert>
using namespace std;
using Z=complex<double>;
struct Cell{double r2,d,h;Z edge;};
struct Axis {
  vector<Cell> x;
  double r=1,s=0;
  Z e=1;
  void add(double length,double magnitude,double angle,int n){
    double width=length/n,z=magnitude/2;
    double a=magnitude*cos(angle),b=magnitude*sin(angle);
    double cs=cos(width*z/2),sn=sin(width*z/2),u=z?sn/z:width/2;
    for(int i=0;i<n;i++){
      double R=r*cs+s*u,S=s*cs-z*r*sn;
      r=R*cs+S*u; s=S*cs-z*R*sn;
      e+=e.real()*Z(expm1(a*width),b*(a?expm1(a*width)/a:width));
      x.push_back({R*R,-2*R*S,width,e});
    }
  }
  void word(double *angles,int bit,double e,int m,double k){
    for(int j=0;j<8;j++)add(1/(8*k),k*e,angles[8*bit+j],m);
  }
};
// c=-1 gives the first observation, c=0 or 1 gives the child.
// The exposed data are two affine polarization slopes and the affine rate.
extern "C" double field(double* phi,double* alpha,double e2,double k,
                        int c,int m,int n,double* out){
  double floor=1;
  for(int a:{0,1})for(int b:{0,1}){
    Axis u,v;
    u.word(phi,a,1.28,m,1);v.word(phi,b,1.28,m,1);
    if(c>=0){
      u.add(1/k,0,0,m);v.add(1/k,0,0,m);
      v.word(alpha,c,e2,m,k);
    }
    v.add(c<0?1/k:1/(k*k),0,0,n);
    floor=min(floor,u.r*u.r+v.r*v.r-1);
    assert(floor>0);
    vector<Z> low(1,1.);
    for(auto x:u.x)low.push_back(x.edge);
    int j=0;double M=0;
    for(auto y:v.x){
      Z left=y.edge,old=1.;
      double row=0;
      int i=0;
      for(auto x:u.x){
        Z bl=low[i],br=low[++i];
        double A=x.r2+y.r2-1,X=x.d/A,Y=y.d/A;
        Z corner=left+br-bl,du,dv,E;
        for(int z=0;z<5;z++){
          du=((br-bl)+(corner-left))/(2*x.h);
          dv=((left-bl)+(corner-br))/(2*y.h);
          E=(left+br+bl+corner)*.25;
          assert(E.real()>0);
          corner=left+br-bl+x.h*y.h*(.5*(X*dv+Y*du)+du*dv/E.real());
        }
        row+=.5*((du*conj(dv)).real()/(E.real()*E.real())-X*Y)*x.h*y.h;
        old=br; low[i-1]=left;left=corner;
      }
      low[i]=left;
      if(j>=int(v.x.size())-n){
        double L=exp(-M-row/2);
        Z flux=2.*(left-old)/(y.h*(left+old).real()*L);
        *out++=flux.real();*out++=flux.imag();*out++=L;
      }
      M+=row;j++;
    }
  }
  return floor;
}
