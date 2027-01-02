// Differentiate all sphere pairs with respect to yaw, hub position and tilt.
// At each station the last two spheres are the fixed reference and mount.
#include <cmath>

struct V {
    double x,y,z;
    V operator-(V v) const { return {x-v.x,y-v.y,z-v.z}; }
    double dot(V v) const { return x*v.x+y*v.y+z*v.z; }
};

extern "C" void moving(int rows, const double *state, double ballast,
                       double shell, int mutual, double *result) {
    constexpr double G=6.67430e-11, pi=3.141592653589793;
    V p[7][11], tangent[7][8];
    double mass[11]={.45,.05,.45,.05,.45,.05,.45,.05,ballast,2.,shell};
    for(int row=0;row<rows;row++,state+=35,result+=35) {
        V force[7][9]={};
        for(int i=0;i<7;i++) {
            double X=.25*i+state[i+7], Y=state[i+14];
            double u=state[i+21], v=state[i+28];
            for(int k=0;k<8;k++) {
                double a=state[i]+pi*k/4, x=.1*std::sin(a), y=.1*std::cos(a);
                p[i][k]={X+x,Y+y,u*x+v*y};
                tangent[i][k]={y,-x,u*y-v*x};
            }
            p[i][8]={X+.75*u,Y+.75*v,-.75};
            p[i][9]={.25*i,0,.25};
            p[i][10]={.25*i,0,.75};
        }
        for(int i=0;i<7;i++) for(int j=i;j<(mutual?7:i+1);j++) {
            // Internal rotor energy is constant for an ideal rigid body.
            for(int a=0;a<11;a++) for(int b=(i==j?9:0);b<(a<9?11:9);b++) {
                V r=p[j][b]-p[i][a];
                double s=r.dot(r), f=G*mass[a]*mass[b]/(s*std::sqrt(s));
                V t={f*r.x,f*r.y,f*r.z};
                if(a<9) {
                    V &F=force[i][a];
                    F.x+=t.x; F.y+=t.y; F.z+=t.z;
                }
                if(b<9) force[j][b]=force[j][b]-t;
            }
        }
        for(int i=0;i<7;i++) {
            V F=force[i][8];
            double yaw=0,x=F.x,y=F.y,u=.75*x,v=.75*y;
            for(int k=0;k<8;k++) {
                V t=tangent[i][k], R=force[i][k];
                yaw+=t.dot(R);
                x+=R.x; y+=R.y;
                u-=t.y*R.z; v+=t.x*R.z;
            }
            result[i]=yaw;
            result[i+7]=x; result[i+14]=y;
            result[i+21]=u; result[i+28]=v;
        }
    }
}
