// Direct integration of the normalized model on the invariant real section.
// Distinct fresh inputs at each gate. The parent contributes two amplitudes.
#include <cuda_runtime.h>
#include <cstdio>
#include <cassert>
#include <cmath>
#include <algorithm>
#define CK(x) do{cudaError_t e=(x);if(e!=cudaSuccess){printf("%s\n",cudaGetErrorString(e));return 1;}}while(0)
struct State {double v[6];};
__device__ State add(State a, State b,double t){
    for(int j=0;j<6;j++) a.v[j]+=t*b.v[j];
    return a;
}
__device__ void prod(State x,double& a,double& b,double& e){
    double u=x.v[0]*x.v[0],v=x.v[1]*x.v[1],w=x.v[2]*x.v[2],z=x.v[3]*x.v[3];
    a=v*z; b=u*w+u*z+v*w; e=(u+v)+(w+z);
}
__device__ State derivative(State h,double c){
    double a,b,E;prod(h,a,b,E);
    double r=c/sqrt(a*a+b*b);
    State d; d.v[4]=r*a; d.v[5]=r*b;
    double u=-(d.v[4]*h.v[4]+d.v[5]*h.v[5])/E;
    for(int j=0;j<4;j++)d.v[j]=h.v[j]*u;
    return d;
}
__device__ State rk(State h,double c,int n){
    double dt=1./n;
    for(int j=0;j<n;j++){
        State k=derivative(h,c),l=derivative(add(h,k,dt*.5),c);
        State m=derivative(add(h,l,dt*.5),c),r=derivative(add(h,m,dt),c);
        for(int i=0;i<6;i++) h.v[i]+=dt/6*(k.v[i]+2*l.v[i]+2*m.v[i]+r.v[i]);
    }
    return h;
}
struct Node {double a,b,err,cons,diff,inverse;int label,fail;};
__device__ double draw(unsigned& z){z=1664525u*z+1013904223u;return double(z)/4294967296.;}
__global__ void level(Node *out,int start,int count,double c,int steps){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count)return;
    unsigned idx=start+i,z=idx+978241u;
    for(int k=0;k<5;k++)draw(z);
    State h{};
    int x=draw(z)<.5, y=draw(z)<.5;
    if(idx==0){
        h.v[x]=.9+.2*draw(z);h.v[1-x]=.1*draw(z)-.05;
    }else{
        Node parent=out[(idx-1)/2];
        h.v[0]=parent.a;h.v[1]=parent.b;x=parent.label;
    }
    h.v[2+y]=.9+.2*draw(z);h.v[3-y]=.1*draw(z)-.05;
    State g=rk(h,c,steps);
    double a,b,E; prod(h,a,b,E);
    double A,B,H; prod(g,A,B,H);
    double norm=sqrt(a*a+b*b),amp=sqrt(1-c*c/E);
    Node w{};w.a=g.v[4]/c;w.b=g.v[5]/c;
    w.diff=fmax(fabs(w.a-a/norm),fabs(w.b-b/norm));
    w.cons=fabs(E-H-g.v[4]*g.v[4]-g.v[5]*g.v[5]);
    State back=rk(g,-c,steps);
    for(int j=0;j<6;j++){
        if(j<4)w.diff=fmax(w.diff,fabs(g.v[j]-amp*h.v[j]));
        w.inverse=fmax(w.inverse,fabs(back.v[j]-h.v[j]));
    }
    w.label=1-x*y;
    w.err=hypot(w.a-(1-w.label),w.b-w.label);
    w.fail=(int(w.b>w.a)!=w.label)||!(w.err<.009)||!isfinite(H);
    out[idx]=w;
}
int main(){
    constexpr int D=17,N=(1<<D)-1;
    Node *a; CK(cudaMallocManaged(&a,sizeof(Node)*N));
    cudaDeviceProp d{}; CK(cudaGetDeviceProperties(&d,0));
    printf("Normalized real flow. RK4 forward and reverse, %d levels\n",D);
    printf("k steps gates failures max_port_err energy_resid analytic_diff reverse_err\n");
    for(int k:{4,8,16,64})for(int n:{16,32,64}){
        for(int j=0;j<D;j++){
            int count=1<<j;
            level<<<(count+127)/128,128>>>(a,count-1,count,sqrt(2./k),n);
            CK(cudaGetLastError());
        }
        CK(cudaDeviceSynchronize());
        double worst=0,bal=0,diff=0,inv=0;int fail=0;
        for(int j=0;j<N;j++){
            worst=std::max(worst,a[j].err);bal=std::max(bal,a[j].cons);
            diff=std::max(diff,a[j].diff);inv=std::max(inv,a[j].inverse);
            fail+=a[j].fail;
        }
        printf("%d %d %d %d %.10g %.4g %.4g %.4g\n",k,n,N,fail,worst,bal,diff,inv);
        if(fail||diff>2.e-6||inv>1.e-5||bal>1.e-5)return 1;
    }
    CK(cudaFree(a));return 0;
}
