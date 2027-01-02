// Reuse the reciprocal pair forces, with a spherical reference at each site.
#define LINE_FORCES
#include "carry.cpp"

extern "C" void loads(int n, const double* q, double* out) {
    Line line(n,0,.1);
    line.loads(Vec(q,q+n));
    for(int i=0;i<n;++i) {
        double u=line.force[i];
        for(int a=8*i;a<8*i+8;++a) for(int j=0;j<n;++j) {
            double d=.25*(j-i), x=d-line.x[a], y=line.y[a];
            double s=x*x+y*y+.25*.25;
            u+=(6.67430e-11/K)*2*line.m[a]*y*d/(s*std::sqrt(s));
        }
        out[i]=u;
    }
}
