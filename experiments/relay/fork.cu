// Independent aligned scalar update and direct nonperiodic convolution.
// The host supplies sampled masks and inputs, but no intermediate fields.
#include <cuda_runtime.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#define CUDA(x) do {cudaError_t rc=(x);if(rc!=cudaSuccess){fprintf(stderr,"%s\n",cudaGetErrorString(rc));exit(2);}} while(0)

using Z=double2;
__device__ double fourth(Z x, double scale=1.) {
    double s=(x.x*x.x+x.y*x.y)*scale*scale;
    return s*s;
}
__global__ void cell(const Z* a,const Z* b,const Z* ref, double* raw,
                     int total, int width, double gain){
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=total) return;
    double u=fourth(a[i],gain), v=fourth(b[i]), w=fourth(ref[i%width]);
    double h=w*w*(w*w-u*v), t=h*h*h*h;
    raw[i]=t*(4.-t*t*t)/3.;
}
__global__ void mask(const double* raw,const Z* matrix,Z* dst,int total,int width){
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=total) return;
    int row=i%width, first=i-row;
    double r=0.,s=0.;
    for(int j=0;j<width;j++){
        Z m=matrix[row*width+j];
        r+=m.x*raw[first+j]; s+=m.y*raw[first+j];
    }
    dst[i]=make_double2(r,s);
}
Z* readArray(int n){
    std::vector<Z> h(n);
    if(fread(h.data(),sizeof(Z),n,stdin)!=size_t(n)) exit(3);
    Z* d;
    CUDA(cudaMalloc(&d,n*sizeof(Z)));
    CUDA(cudaMemcpy(d,h.data(),n*sizeof(Z),cudaMemcpyHostToDevice));
    return d;
}
int main(int argc,char** argv) {
    if(argc!=4) return 1;
    int n=atoi(argv[1]), width=atoi(argv[2]);
    if(n<1 || n>65536 || width<1 || width>4096) return 1;
    int len=n*width, blocks=(len+127)/128;
    double g=atof(argv[3]);
    Z* mat=readArray(width*width);
    Z* a=readArray(len); Z* b=readArray(len);
    Z* c=readArray(len); Z* d=readArray(len);
    Z* ref=readArray(width);
    double* tmp;
    CUDA(cudaMalloc(&tmp,len*sizeof(double)));
    std::vector<Z> h(len);
    auto run=[&](Z* x,Z* y,double gain){
        Z* value;
        CUDA(cudaMalloc(&value,len*sizeof(Z)));
        cell<<<blocks,128>>>(x,y,ref,tmp,len,width,gain);
        CUDA(cudaGetLastError());
        mask<<<blocks,128>>>(tmp,mat,value,len,width);
        CUDA(cudaGetLastError());
        CUDA(cudaMemcpy(h.data(),value,len*sizeof(Z),cudaMemcpyDeviceToHost));
        if(fwrite(h.data(),sizeof(Z),len,stdout)!=size_t(len)) exit(4);
        return value;
    };
    Z* parent=run(a,b,1.);
    Z* left=run(parent,c,1.+g);
    Z* right=run(parent,d,1.-g);
    for(Z* p:{mat,a,b,c,d,ref,parent,left,right}) CUDA(cudaFree(p));
    CUDA(cudaFree(tmp));
}
