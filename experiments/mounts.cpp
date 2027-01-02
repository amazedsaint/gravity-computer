#define LINE_FORCES
#include "carry.cpp"

// Rows contain absolute wheel angles in the first n columns.
extern "C" void gravity(int n, int count, int stride, const double* data,
                        double mass, double* out) {
    Line line(n,0,.1);
    for(int k=0;k<count;++k) {
        line.loads(Vec(data,data+n));
        for(int i=0;i<n;++i) {
            double u=line.force[i];
            for(int a=8*i;a<8*i+8;++a) for(int j=0;j<n;++j) {
                double d=.25*(j-i), x=d-line.x[a], y=line.y[a];
                double s=x*x+y*y+.25*.25, t=s+.5;
                u+=(6.67430e-11/K)*line.m[a]*y*d*
                    (2/(s*std::sqrt(s))+mass/(t*std::sqrt(t)));
            }
            *out++=u;
        }
        data+=stride;
    }
}
