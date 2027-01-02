// Newton sum on local point lists. State is measured at the fiber attachment.
// The moving elements use the linearized rigid displacement for spindle tilt.
#include <cmath>
struct V {
    double x,y,z;
    V operator-(V r) const { return {x-r.x,y-r.y,z-r.z}; }
    double dot(V r) const { return x*r.x+y*r.y+z*r.z; }
};

extern "C" void attraction(int rows,int nm,int nt,const double *parts,const double *q,
                            int mutual,double *out) {
    constexpr double G=6.67430e-11;
    V p[7][32], arm[7][32];
    for(int row=0;row<rows;row++,q+=35,out+=35){
        V f[7][32]={};
        for(int i=0;i<7;++i){
            double sn=std::sin(q[i]),cs=std::cos(q[i]),u=q[i+21],v=q[i+28];
            for(int k=0;k<nt;++k){
                const double *a=parts+4*k;
                if(k<nm){
                    double x=cs*a[0]+sn*a[1],y=cs*a[1]-sn*a[0],z=a[2];
                    arm[i][k]={x,y,z};
                    p[i][k]={.25*i+q[i+7]+x-z*u,q[i+14]+y-z*v,z+u*x+v*y};
                } else p[i][k]={.25*i+a[0],a[1],a[2]};
            }
        }
        for(int i=0;i<7;++i) for(int j=i;j<(mutual?7:i+1);++j){
            for(int a=0;a<nt;++a) for(int b=i==j?nm:0;b<(a<nm?nt:nm);++b){
                V r=p[j][b]-p[i][a];
                double l=r.dot(r),scale=G*parts[4*a+3]*parts[4*b+3]/(l*std::sqrt(l));
                V t={scale*r.x,scale*r.y,scale*r.z};
                if(a<nm){
                    V &h=f[i][a];
                    h.x+=t.x; h.y+=t.y; h.z+=t.z;
                }
                if(b<nm) f[j][b]=f[j][b]-t;
            }
        }
        for(int i=0;i<7;++i){
            double w=0,x=0,y=0,u=0,v=0;
            for(int k=0;k<nm;++k){
                V r=arm[i][k],a=f[i][k];
                w+=a.x*r.y-a.y*r.x+a.z*(q[i+21]*r.y-q[i+28]*r.x);
                x+=a.x; y+=a.y;
                u+=r.x*a.z-r.z*a.x;
                v+=r.y*a.z-r.z*a.y;
            }
            out[i]=w; out[i+7]=x; out[i+14]=y; out[i+21]=u; out[i+28]=v;
        }
    }
}
