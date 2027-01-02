// Rigid clusters, static independent y-axis tilts, full 3D Newton forces.
#include <cmath>
struct V {
    double x,y,z;
    V operator-(V v) const { return {x-v.x,y-v.y,z-v.z}; }
    double dot(V v) const { return x*v.x+y*v.y+z*v.z; }
};

extern "C" void loads(int rows, int stride, const double* angles, const double* setup,
                      double shell, int mutual, double* out) {
    constexpr double g=9.80665, G=6.67430e-11, K=1e-5, pi=3.141592653589793;
    V p[7][11], tangent[7][8];
    double m[7][11], torque[7];
    for(int row=0;row<rows;row++,angles+=stride) {
        for(int i=0;i<7;i++) {
            const double* data=setup+5*i;
            double x=.25*i+data[0], y=data[1], z=data[2];
            double t=data[3], sn=std::sin(t), cs=std::cos(t);
            torque[i]=.2*data[4]*g*sn*std::cos(angles[i]);
            for(int k=0;k<8;k++) {
                double a=angles[i]+pi*k/4, u=.1*std::sin(a), v=.1*std::cos(a);
                p[i][k]={x+cs*u,y+v,z-sn*u};
                tangent[i][k]={cs*v,-u,-sn*v};
                m[i][k]=(k%2?.05:.45)+(k==0?data[4]:(k==4?-data[4]:0.));
            }
            for(int k=8;k<11;k++) {
                double h=k==8?.25:(k==9?.75:-.75);
                p[i][k]={x+h*sn,y,z+h*cs};
                m[i][k]=k==8?2.:(k==9?shell:.00268*shell/.023);
            }
        }
        if(mutual) for(int i=0;i<7;i++) for(int j=i+1;j<7;j++) {
            for(int a=0;a<11;a++) for(int b=0;b<(a<8?11:8);b++) {
                V r=p[j][b]-p[i][a];
                double s=r.dot(r), f=G*m[i][a]*m[j][b]/(s*std::sqrt(s));
                if(a<8) torque[i]+=f*tangent[i][a].dot(r);
                if(b<8) torque[j]-=f*tangent[j][b].dot(r);
            }
        }
        for(double v:torque) *out++=v/K;
    }
}
