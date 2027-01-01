#include <cmath>
#include <vector>
#include <cassert>
#include <algorithm>
struct V {double x,y;};
V operator+(V a,V b){return {a.x+b.x,a.y+b.y};}
V operator-(V a,V b){return {a.x-b.x,a.y-b.y};}
V operator*(V a,double b){return {a.x*b,a.y*b};}
double dot(V a,V b){return a.x*b.x+a.y*b.y;}
V rot(V a){return {-a.y,a.x};}
struct C{double r2,dx,h; V f;};
std::vector<C> make(double e,double* phi,int n,int m,double w,int points){
  std::vector<C> x;
  for(int j=0;j<n*m;j++){
    double t=(j+.5)/(n*m),r=cos(e*t/2),s=sin(e*t/2);
    x.push_back({r*r,r*s*e,1./(n*m),V{cos(phi[j/m]),sin(phi[j/m])}*(e*r)});
  }
  for(int j=0;j<points;j++){
    double a=e*.5,s=sin(a),r=cos(a)-s*a*w*(j+.5)/points;
    x.push_back({r*r,r*s*e,w/points,{0,0}});
  }
  return x;
}
extern "C" void nextstep(double e,double* phi,int n,int m,double w,int points,double *out,double* alpha,int count,double e2,int control){
  int extend=1;
  std::vector<V> base;
  int l=0;
  for(int a:{0,1})for(int b:{0,1}){
    auto u=make(e,phi+a*n,n,m,w,extend?m:0),v=make(e,phi+b*n,n,m,w,m);
    double R=cos(e/2)-sin(e/2)*e*.5*w,S=-e*.5*sin(e/2)*w;
    double z=e2/2;
    for(int t=0;t<count*m;t++){
      double phi=alpha[t/m],b=z*(t+.5)/(count*m);
      double r=R*cos(b)+S*sin(b)/z,s=S*cos(b)-R*z*sin(b);
      v.push_back({r*r,-2*r*s,1./(count*m),V{cos(phi),sin(phi)}*(r*e2)});
    }
    double rf=R*cos(z)+S*sin(z)/z,sf=S*cos(z)-R*z*sin(z);
    for(int t=0;t<points;t++){
      double r=rf+sf*w*(t+.5)/points;
      v.push_back({r*r,-2*r*sf,w/points,{0,0}});
    }
    std::vector<V> top;
    for(auto c:u)top.push_back(c.f);
    double M=0;int j=0;
    for(auto y:v){
      // Counterfactual interventions at the actual entrance to the child.
      if(j==(n+1)*m){
        if(!a&&!b)base=top;
        for(int t=0;t<(int)top.size();t++){
          if(t<n*m){
            if(control==4 || control==5 || control==8 || control==9)top[t]=base[t];
          }else{
            if(control==1 || control==3 || control==8)top[t].x=0;
            if(control==2 || control==3 || control==5 || control==8 || control==9)top[t].y=0;
            if(control==6 || control==9)top[t].x*=-1;
          }
        }
      }
      V q=y.f; int i=0; double row=0;
      for(auto x:u){
        double A=x.r2+y.r2-1,X=x.dx/A,Y=y.dx/A,t=1/sqrt(A);
        assert(A>0);
        V p=top[i],f=p,g=q;
        for(int z=0;z<3;z++){
          V a1=g*(.5*X)+rot(f)*(g.y*t),b1=f*(.5*Y)+rot(g)*(f.y*t);
          f=p+a1*(.5*y.h);g=q+b1*(.5*x.h);
        }
        top[i]=f*2-p;q=g*2-q;
        row+=.5*(dot(f,g)/A-X*Y)*x.h*y.h;
        i++;
      }
      if((control==7 && j>=n*m && j<(n+1)*m) || (control!=7 && j>=(n+count+1)*m)){
        double A=(extend?R*R:pow(cos(e/2),2))+y.r2-1;
        out[l++]=q.x/sqrt(A);out[l++]=q.y/sqrt(A);out[l++]=exp(-M-.5*row);
      }
      M+=row;j++;
    }
  }
}
