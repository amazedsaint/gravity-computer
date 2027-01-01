// One independent transfer and two clock traces per grid point.
// stdout contains native-endian float64 records, consumed by grid.py.
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

constexpr double PI = 3.14159265358979323846;
constexpr int nmax = 512;
__constant__ double shape[2*nmax+1];

struct Pair { double x, v; };
struct Frame { Pair a, b; };
struct Record { Frame x,y; double minimum,ex,ey; };
static_assert(sizeof(Record) == 11*sizeof(double));

__device__ Pair step(Pair q,double dt,double f,double g,double k) {
    double x=q.x,v=q.v;
    double a=f*x, w=v+dt*a/2, b=g*(x+dt*v/2);
    double y=v+dt*b/2, c=g*(x+dt*w/2), z=v+dt*c, d=k*(x+dt*y);
    return {x+dt*(v+2*w+2*y+z)/6,v+dt*(a+2*b+2*c+d)/6};
}
__device__ void drift(Frame &m,double &low,double len) {
    m.a.x+=len*m.a.v;
    m.b.x+=len*m.b.v;
    low=fmin(low,m.a.x);
}
__device__ Frame transfer(double a,double b,int n,double &low) {
    Frame m={{1,0},{0,1}};
    for(int p=0;p<2;++p){
        drift(m,low,p==0?.125:.75);
        double r=p==0?a:b;
        for(int i=0;i<2*n;i+=2){
            double f=r*shape[i],g=r*shape[i+1],k=r*shape[i+2];
            m.a=step(m.a,.25/n,f,g,k);
            m.b=step(m.b,.25/n,f,g,k);
            low=fmin(low,m.a.x);
        }
    }
    drift(m,low,.875);
    return m;
}

// Real and imaginary parts of -F'' / Omega^2 at 16 cycles.
__device__ Pair sample(double phase,double gain) {
    double t=phase/32;
    if(fabs(t)>=PI/2) return {0,0};
    double x=cos(t),z=x*x;
    double r=gain*(z*z-(12*z-16*z*z)/1024),i=gain*x*z*sin(t)/4;
    double s,c;
    sincos(phase,&s,&c);
    return {r*c-i*s,r*s+i*c};
}

__device__ double error(Frame m,Frame other,double ref,bool y,int count) {
    double num=0,den=0, k=2*PI*1024*(y?.25:1.)/sqrt(2.);
    double delay=m.b.x/m.a.x-ref;
    for(int i=0;i<=count;++i) {
        double t=(2.*i/count-1.)/64,s=t/sqrt(2.);
        double w=m.a.x+s*m.a.v,z=other.a.x+s*other.a.v;
        double phase=k*(s+(y?5.:.5)*(delay+s/(m.a.x*w)));
        Pair actual=sample(phase,1./sqrt(w*z));
        Pair ideal=sample(2*PI*1024*t*(y?.625:1.),sqrt(sqrt(1.6)));
        double a=actual.x-ideal.x,b=actual.v-ideal.v;
        num+=a*a+b*b;
        den+=ideal.x*ideal.x+ideal.v*ideal.v;
    }
    return sqrt(num/den);
}
__global__ void grid(Record *out,int side,int n,int count,double span,
                     double a,double b,double ix,double iy) {
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=side*side) return;
    a*=1.+span*(2.*(j/side)/(side-1)-1.);
    b*=1.+span*(2.*(j%side)/(side-1)-1.);
    double low=1.;
    Frame x=transfer(a,b,n,low),y=transfer(-a,-b,n,low);
    out[j]={x,y,low,error(x,y,ix,false,count),error(y,x,iy,true,count)};
}

void check(cudaError_t e) {
    if(e!=cudaSuccess) { std::fprintf(stderr,"%s\n",cudaGetErrorString(e)); std::exit(1); }
}
int main(int argc,char **argv) {
    if(argc!=9) return 2;
    int side=std::atoi(argv[1]),n=std::atoi(argv[2]),count=std::atoi(argv[3]);
    if(side<3 || side>1025 || n<4 || n>nmax || count<128 || count>8192) return 2;
    double table[2*nmax+1];
    for(int i=0;i<=2*n;++i)
        table[i]=(512./35)*std::pow(std::cos(PI*(double(i)/(2*n)-.5)),8);
    check(cudaMemcpyToSymbol(shape,table,(2*n+1)*sizeof(double)));
    std::vector<Record> results(side*side);
    Record *buffer;
    size_t bytes=results.size()*sizeof(Record);
    check(cudaMalloc(&buffer,bytes));
    grid<<<(side*side+127)/128,128>>>(buffer,side,n,count,std::atof(argv[4]),
        std::atof(argv[5]),std::atof(argv[6]),std::atof(argv[7]),std::atof(argv[8]));
    check(cudaGetLastError());
    check(cudaMemcpy(results.data(),buffer,bytes,cudaMemcpyDeviceToHost));
    check(cudaFree(buffer));
    return std::fwrite(results.data(),1,bytes,stdout)==bytes ? 0 : 3;
}
