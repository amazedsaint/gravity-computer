// Harmonic reduced vacuum equations, signature -+++, no linearization.
// Compile with nvcc or with g++ -x c++. All fields are double, component-major.
#include <algorithm>
#include <cmath>
#include <memory>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define LOCAL __device__ __forceinline__
#define UNROLL _Pragma("unroll")
#else
#define LOCAL inline
#define UNROLL
#endif
namespace {
struct Box { int nx,ny,nz; double h;
#ifdef __CUDACC__
    __host__ __device__
#endif
    int size() const { return nx*ny*nz; }
};
LOCAL int sym(int a,int b) {
    int i=a<b?a:b, j=a<b?b:a;
    return (7-i)*i/2+j;
}
LOCAL double diff(const double *u,int s) {
    return (8*(u[s]-u[-s])-(u[2*s]-u[-2*s]))/12;
}
LOCAL double diff2(const double *u,int s) {
    return (16*((u[s]-u[0])+(u[-s]-u[0]))-((u[2*s]-u[0])+(u[-2*s]-u[0])))/12;
}
// The pivots are nonzero near Minkowski space. This solver targets weak fields.
LOCAL void inverse(const double *u,int n,double g[4][4]) {
    double a[4][4];
    UNROLL for(int i=0;i<4;i++) {
        UNROLL for(int j=0;j<4;j++) {
            g[i][j]=(i==j);
            a[i][j]=(i==j?(i?1.:-1.):0.)+u[n*sym(i,j)];
        }
    }
    UNROLL for(int k=0;k<4;k++){
        double s=1/a[k][k];
        UNROLL for(int j=0;j<4;j++){a[k][j]*=s;g[k][j]*=s;}
        UNROLL for(int i=0;i<4;i++) if(i!=k){
            double t=a[i][k];
            UNROLL for(int j=0;j<4;j++){a[i][j]-=t*a[k][j];g[i][j]-=t*g[k][j];}
        }
    }
}
// Accumulate sign * 2 g^cd g^ef T_ace T_bdf.
LOCAL void contract(double q[10],const double g[4][4],const double T[4][4][4],int sign){
    UNROLL for(int a=0;a<4;a++){
        double h[4][4]={}, r[4][4]={};
        UNROLL for(int d=0;d<4;d++){
            UNROLL for(int e=0;e<4;e++){
                UNROLL for(int c=0;c<4;c++) h[d][e]+=g[c][d]*T[a][c][e];
            }
        }
        UNROLL for(int d=0;d<4;d++){
            UNROLL for(int f=0;f<4;f++){
                UNROLL for(int e=0;e<4;e++) r[d][f]+=h[d][e]*g[e][f];
            }
        }
        UNROLL for(int b=a;b<4;b++){
            double s=0;
            UNROLL for(int d=0;d<4;d++){
                UNROLL for(int f=0;f<4;f++) s+=r[d][f]*T[b][d][f];
            }
            q[sym(a,b)]+=sign*2*s;
        }
    }
}
LOCAL void rhs(const double *u,Box box,double out[20]){
    int n=box.size(), stride[3]={box.ny*box.nz,box.nz,1};
    double g[4][4], D[4][4][4], G[4][4][4], q[10]={};
    inverse(u,n,g);
    double inv=1/box.h;
    UNROLL for(int a=0;a<4;a++){
        UNROLL for(int c=0;c<4;c++){
            int m=sym(a,c);
            D[a][c][0]=u[(m+10)*n];
            UNROLL for(int i=0;i<3;i++) D[a][c][i+1]=diff(u+m*n,stride[i])*inv;
        }
    }
    contract(q,g,D,1);
    UNROLL for(int a=0;a<4;a++){
        UNROLL for(int c=0;c<4;c++){
            UNROLL for(int e=0;e<4;e++)
                G[a][c][e]=.5*(D[a][c][e]+D[a][e][c]-D[c][e][a]);
        }
    }
    contract(q,g,G,-1);
    UNROLL for(int m=0;m<10;m++){
        const double *f=u+m*n, *v=f+10*n;
        double lap=0, mixed=0;
        UNROLL for(int i=0;i<3;i++){
            int s=stride[i];
            lap+=g[i+1][i+1]*diff2(f,s);
            mixed+=g[0][i+1]*diff(v,s);
            UNROLL for(int j=i+1;j<3;j++){
                int t=stride[j];
                lap+=.5*g[i+1][j+1]*(diff2(f,s+t)-diff2(f,s-t));
            }
        }
        out[m]=*v;
        out[m+10]=(q[m]-(2*mixed+lap*inv)*inv)/g[0][0];
    }
}
LOCAL void cell(int p,Box box,const double *base,const double *u,double *dst,
                double *sum,int stage,double dt){
    int x=p/(box.ny*box.nz),y=p/box.nz%box.ny,z=p%box.nz;
    bool boundary=x<2||x>=box.nx-2||y<2||y>=box.ny-2||z<2||z>=box.nz-2;
    double k[20]={};
    if(!boundary) rhs(u+p,box,k);
    UNROLL for(int m=0;m<20;m++){
        int i=p+m*box.size();
        if(stage==3) dst[i]=base[i]+dt/6*(sum[i]+k[m]);
        else {
            sum[i]=stage==0?k[m]:sum[i]+2*k[m];
            dst[i]=base[i]+(stage==2?dt:.5*dt)*k[m];
        }
    }
}
#ifdef __CUDACC__
__global__ void step(Box box,const double *base,const double *u,double *dst,double *sum,int stage,double dt){
    int p=blockIdx.x*blockDim.x+threadIdx.x;
    if(p<box.size()) cell(p,box,base,u,dst,sum,stage,dt);
}
struct Free { void operator()(double *p)const{cudaFree(p);} };
#define CUDA_CHECK(stmt) do{auto err=(stmt); if(err!=cudaSuccess)return int(err);}while(0)
#endif
// Cell-centred 2:1 patch. Interpolate only the two ghost layers, at the
// *same* RK stage. Lagrange interpolation is exact through degree 5 per axis.
LOCAL int weights(int i,double w[6],int pad){
    double a=(i&1)?2.25:2.75;
    for(int k=0;k<6;k++){
        double r=1;
        for(int j=0;j<6;j++) if(k!=j) r*=(a-j)/(k-j);
        w[k]=r;
    }
    return pad+i/2-((i&1)?2:3);
}
LOCAL void fill(int p,Box f,double *u,Box c,const double *v){
    int x=p/(f.ny*f.nz), y=p/f.nz%f.ny, z=p%f.nz;
    if(x>=2&&x<f.nx-2&&y>=2&&y<f.ny-2&&z>=2&&z<f.nz-2) return;
    double a[6],b[6],d[6];
    int ix=weights(x,a,(c.nx-f.nx/2)/2),iy=weights(y,b,(c.ny-f.ny/2)/2),iz=weights(z,d,(c.nz-f.nz/2)/2);
    for(int m=0;m<20;m++){
        double r=0;
        const double *s=v+m*c.size()+((ix*c.ny+iy)*c.nz+iz);
        for(int i=0;i<6;i++) for(int j=0;j<6;j++){
            double line=0;
            UNROLL for(int k=0;k<6;k++) line+=s[(i*c.ny+j)*c.nz+k]*d[k];
            r+=a[i]*b[j]*line;
        }
        u[p+m*f.size()]=r;
    }
}
#ifdef __CUDACC__
__global__ void ghost(Box f,double *u,Box c,const double *v){
    int p=blockIdx.x*blockDim.x+threadIdx.x;
    if(p<f.size()) fill(p,f,u,c,v);
}
#endif
}
extern "C" int evolve_nested(double *u,int nx,int ny,int nz,double h,double dt,int steps,
                             double *coarse,int cx,int cy,int cz){
    if(!u||nx<5||ny<5||nz<5||1LL*nx*ny*nz>100000000||h<=0||dt<=0||steps<0) return -1;
    bool nested=coarse!=nullptr;
    if(nested&&(nx%4||ny%4||nz%4||cx<nx/2+8||cy<ny/2+8||cz<nz/2+8||cx%2||cy%2||cz%2||1LL*cx*cy*cz>100000000)) return -2;
    Box box[2]={{nx,ny,nz,h},{cx,cy,cz,2*h}};
    size_t n[2]={20ULL*box[0].size(),20ULL*box[1].size()};
    size_t length=4*(n[0]+(nested?n[1]:0));
#ifdef __CUDACC__
    double *v=nullptr;
    CUDA_CHECK(cudaMalloc(&v,length*sizeof(double)));
    std::unique_ptr<double,Free> storage(v);
    CUDA_CHECK(cudaMemcpy(v,u,n[0]*sizeof(double),cudaMemcpyHostToDevice));
    if(nested) CUDA_CHECK(cudaMemcpy(v+4*n[0],coarse,n[1]*sizeof(double),cudaMemcpyHostToDevice));
#else
    std::unique_ptr<double[]> storage(new double[length]);
    double *v=storage.get();
    std::copy(u,u+n[0],v);
    if(nested) std::copy(coarse,coarse+n[1],v+4*n[0]);
#endif
    for(int t=0;t<steps;t++) for(int s=0;s<4;s++){
        int r=s==0?0:(s==2?2:1), w=s==3?0:(s==1?2:1);
        if(nested){
            double *fine=v+r*n[0], *far=v+4*n[0]+r*n[1];
#ifdef __CUDACC__
            ghost<<<(box[0].size()+127)/128,128>>>(box[0],fine,box[1],far);
            CUDA_CHECK(cudaGetLastError());
#else
            #pragma omp parallel for
            for(int i=0;i<box[0].size();i++) fill(i,box[0],fine,box[1],far);
#endif
        }
        for(int j=0;j<=(nested?1:0);j++){
            double *base=j==0?v:v+4*n[0];
            const double *src=base+r*n[j];
            double *dst=base+w*n[j];
#ifdef __CUDACC__
            step<<<(box[j].size()+127)/128,128>>>(box[j],base,src,dst,base+3*n[j],s,dt);
            CUDA_CHECK(cudaGetLastError());
#else
            #pragma omp parallel for
            for(int i=0;i<box[j].size();i++) cell(i,box[j],base,src,dst,base+3*n[j],s,dt);
#endif
        }
    }
#ifdef __CUDACC__
    CUDA_CHECK(cudaMemcpy(u,v,n[0]*sizeof(double),cudaMemcpyDeviceToHost));
    if(nested) CUDA_CHECK(cudaMemcpy(coarse,v+4*n[0],n[1]*sizeof(double),cudaMemcpyDeviceToHost));
#else
    std::copy(v,v+n[0],u);
    if(nested) std::copy(v+4*n[0],v+4*n[0]+n[1],coarse);
#endif
    return 0;
}
extern "C" int evolve(double *u,int nx,int ny,int nz,double h,double dt,int steps){
    return evolve_nested(u,nx,ny,nz,h,dt,steps,nullptr,0,0,0);
}
