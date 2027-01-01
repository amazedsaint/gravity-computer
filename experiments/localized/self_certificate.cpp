// Directed interval quadrature. Invoke through self_certificate.py,
// which generates the azimuthal mean in a temporary include directory.
#include <immintrin.h>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cassert>
#include <limits>
#include <cstdlib>
static_assert(std::numeric_limits<double>::is_iec559);
static_assert(std::numeric_limits<double>::digits == 53);

// Bounds (-lower, upper) in round-toward-positive-infinity mode.
struct I {
    __m128d v;
    I(double a=0) : v(_mm_set_pd(a,-a)) {}
    explicit I(__m128d a):v(a){}
    double lo() const {return -_mm_cvtsd_f64(v);}
    double hi() const {return _mm_cvtsd_f64(_mm_unpackhi_pd(v,v));}
};
I operator+(I a,I b){return I(_mm_add_pd(a.v,b.v));}
I operator-(I a){return I(_mm_shuffle_pd(a.v,a.v,1));}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
    // For each endpoint c of b, if c>=0 use c*a, else (-c)*(-a).
    __m128d l=_mm_unpacklo_pd(b.v,b.v),h=_mm_unpackhi_pd(b.v,b.v);
    __m128d rev=(-a).v;
    __m128d x=_mm_blendv_pd(rev,a.v,l);
    __m128d y=_mm_blendv_pd(a.v,rev,h);
    __m128d s=_mm_set1_pd(-0.0);
    return I(_mm_max_pd(_mm_mul_pd(x,_mm_andnot_pd(s,l)),
                        _mm_mul_pd(y,_mm_andnot_pd(s,h))));
}
I operator/(I a,I b){
    assert(b.lo()>0);
    return a*I(_mm_div_pd(_mm_set1_pd(-1.),(-b).v));
}
I read(){
    double l,h;
    if(scanf("%la %la",&l,&h)!=2 || !(l<=h)) std::abort();
    return I(_mm_set_pd(h,-l));
}

I mean(I x,I p,I F,I s2,I s3,I s4,I c2,I c3,I d2,I d3,I d4){
#include <self_mean.inc>
}
// Coefficients of degree 0 through 4 in a perturbation of squared radius.
struct J { I a[5]; };
J operator*(J a,J b){
    J out{};
    for(int j=0;j<=4;j++){
        out.a[j]=a.a[0]*b.a[j];
        for(int k=1;k<=j;k++)out.a[j]=out.a[j]+a.a[k]*b.a[j-k];
    }
    return out;
}
struct Pulse{J S,C;};
Pulse pulse(I r,I t,bool plus){
    I w=I(1)/r,z=w*w;
    // ri(h) = 1/sqrt(r*r+h). The branch plus is active if r+t<1.
    J ri{}; ri.a[0]=w;
    for(int j=1;j<=4;j++)ri.a[j]=ri.a[j-1]*(.5-j)*z/j;
    J minus{},pos{};
    for(int j=0;j<=4;j++){
        I u=(j==0)?(1-r*r-t*t):I(j==1?-1:0);
        I a=(r*r*ri.a[j]+(j?ri.a[j-1]:I()))*(2*t);
        minus.a[j]=u+a;
        pos.a[j]=u-a;
    }
    auto tenth=[](J a){J b=a*a,c=b*b;return c*c*b;};
    J m=tenth(minus),b=plus?tenth(pos):J();
    J ms=m*minus,bs=plus?b*pos:J();
    J sum{},diff{},sg{};
    for(int j=0;j<=4;j++){
        sum.a[j]=m.a[j]+b.a[j];diff.a[j]=b.a[j]-m.a[j];sg.a[j]=ms.a[j]-bs.a[j];
    }
    J S=sg*ri,C=diff*ri;
    for(int j=2;j<=4;j++){
        S.a[j]=S.a[j]/31680;
        C.a[j]=(sum.a[j]+C.a[j]*t)/1440;
    }
    return {S,C};
}

void check_rounding(){
    if(std::fegetround()!=FE_UPWARD || _MM_GET_ROUNDING_MODE()!=_MM_ROUND_UP ||
       std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW|FE_UNDERFLOW))
        std::abort();
}

int main(){
    constexpr int n=248;
    I F=read(),norm=read(),L=read(), X[n],W[n];
    for(int j=0;j<n;j++){X[j]=read(); W[j]=read();}
    if(std::fesetround(FE_UPWARD)!=0 || std::feclearexcept(FE_ALL_EXCEPT)!=0)
        return 1;
    check_rounding();
    I T(.625), inv=I(1)/L, k=inv*inv;
    I delta=1+L+T-F;
    I outer[n];
    #pragma omp parallel for
    for(int i=0;i<n;i++){
        check_rounding();
        I aa=delta*X[i], row{};
        for(int j=0;j<n;j++){
            I bb=(delta-aa)*X[j], sum{};
            // No support decisions made by floating-point comparisons.
            I stop[]={I(0),aa*.5,T-bb*.5,T};
            for(int q=0;q<3;q++){
                I time{},length=stop[q+1]-stop[q];
                for(int l=0;l<n;l++){
                    I t=stop[q]+length*X[l],r=1+t-aa,v=L+T-t-bb;
                    I x=(r*r-v*v+F*F)/(2*F), p=r*r-x*x;
                    auto H=pulse(r,t,q==0);
                    auto D=pulse(v*inv,(T-t)*inv,q==2).C;
                    I m=mean(x,p,F,H.S.a[2],H.S.a[3],H.S.a[4],H.C.a[2],H.C.a[3],
                             k*D.a[2],k*k*D.a[3],k*k*k*D.a[4]);
                    time=time+W[l]*m*r*v;
                }
                sum=sum+length*time;
            }
            row=row+W[j]*sum;
        }
        outer[i]=W[i]*(delta-aa)*row;
        check_rounding();
    }
    I total{};
    for(int i=0;i<n;i++)total=total+outer[i];
    I result=total*delta*norm;
    check_rounding();
    if(std::fesetround(FE_TONEAREST)!=0) return 1;
    printf("%a %a\n",result.lo(),result.hi());
}
