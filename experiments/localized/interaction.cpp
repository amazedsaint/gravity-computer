// Three-dimensional vacuum perturbation theory in synchronous coordinates.
// Retarded projection of the mixed second variation onto two compact TT tests.
// No time stepper, finite box, identifying threshold, or learned gate is used.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>

using V = std::array<double,3>;
using Mat = std::array<V,3>;
using D3 = std::array<Mat,3>;
constexpr V Z={0,0,1}, Y={0,1,0};
inline V cross(V a,V b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline double dot(V a,V b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
inline V scale(V v,double a){return {v[0]*a,v[1]*a,v[2]*a};}
inline V add(V a,V b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}

// Degree-four jet in s = |x|^2. Coefficients include 1/j!.
struct Jet {
    double a[5];
    Jet operator+(const Jet &q) const {
        Jet p; for(int i=0;i<5;i++) p.a[i]=a[i]+q.a[i]; return p;
    }
    Jet operator*(double d) const {
        Jet p; for(int i=0;i<5;i++) p.a[i]=a[i]*d; return p;
    }
    Jet operator*(const Jet &q) const {
        Jet p{};
        for(int i=0;i<5;i++) for(int j=0;j<=i;j++) p.a[i]+=a[j]*q.a[i-j];
        return p;
    }
};
inline Jet power(Jet x,int n) {
    Jet y{{1}}; while(n){if(n&1) y=y*x; x=x*x; n>>=1;}return y;
}
struct Kernels{Jet S,C;};
inline Kernels kernels(double s,double t) {
    double r=std::sqrt(s);
    if(std::abs(r-t)>=1) return {};
    // Avoid subtractive cancellation near the centre by using the even
    // polynomial obtained after cancelling r. C is the t derivative of S.
    if(r<.12 && r+t<1) {
        Jet u{{s,1}}, v{{1-t*t-s,-1}}, p{},q{};
        double bin=1;
        for(int j=1;j<=11;j++){
            bin*=double(12-j)/j;
            if(j%2==0) continue;
            Jet a=power(u,(j-1)/2)*(bin/15840.);
            Jet b=power(v,11-j);
            p=p+a*b*std::pow(2*t,j);
            q=q+a*b*(2*j*std::pow(2*t,j-1));
            if(j<11) q=q+a*power(v,10-j)*(-(11-j)*std::pow(2*t,j+1));
        }
        return {p,q};
    }
    if(r==0) return {};
    Jet ri{{1/r}},base{{1-s-t*t,-1}};
    for(int j=1;j<=4;j++) ri.a[j]=ri.a[j-1]*((.5-j)/(s*j));
    Jet rt=ri*Jet{{s,1}}*(2*t);
    Jet a=base+rt,b=base+rt*(-1);
    Jet a10=power(a,10), b10=r+t<1?power(b,10):Jet{};
    Jet S=(a10*a+b10*b*(-1))*ri*(1./31680);
    Jet C=(a10+b10+(b10+a10*(-1))*ri*t)*(1./1440);
    return {S,C};
}

// Apply the cubic TT operator to a radial scalar and its first derivative.
struct Field {Mat h; D3 grad;};
inline Field tensor(V x,V e,Jet g){
    double s=dot(x,x),a=dot(e,x);
    V v=cross(e,x),b=add(scale(e,s),scale(x,-a));
    V d=add(scale(e,32*g.a[2]),scale(b,48*g.a[3]));
    Field F;
    for(int i=0;i<3;i++) for(int j=0;j<3;j++)
        F.h[i][j]=v[i]*d[j]+v[j]*d[i];
    for(int l=0;l<3;l++) {
        V el{};el[l]=1;
        V dv=cross(e,el);
        V db=add(scale(e,2*x[l]),add(scale(x,-e[l]),scale(el,-a)));
        V dd=add(scale(e,192*x[l]*g.a[3]),
                 add(scale(db,48*g.a[3]),scale(b,384*x[l]*g.a[4])));
        for(int i=0;i<3;i++) for(int j=0;j<3;j++)
            F.grad[l][i][j]=dv[i]*d[j]+dv[j]*d[i]+v[i]*dd[j]+v[j]*dd[i];
    }
    return F;
}
struct Wave {Mat h,vel; D3 gamma;};
inline Wave incident(V x,V e,Kernels k){
    Field f=tensor(x,e,k.S*(-2));
    Wave w{f.h,tensor(x,e,k.C*(-2)).h,{}};
    for(int l=0;l<3;l++) for(int i=0;i<3;i++) for(int j=0;j<3;j++)
        w.gamma[l][i][j]=.5*(f.grad[i][j][l]+f.grad[j][i][l]-f.grad[l][i][j]);
    return w;
}

// Mixed coefficient of extrinsic curvature at T, tested against D.
// +d_k D_ij h_km Gamma^m_ij - D_ij (Gamma^k_jm Gamma^m_ik + v_im v_mj/2)
// includes both assignments of the two incident waves.
inline double pairK(const Wave &a,const Wave &b,const Field &d,double inv){
    double z=0;
    for(int i=0;i<3;i++) for(int j=0;j<3;j++) for(int m=0;m<3;m++){
        z-=d.h[i][j]*a.vel[i][m]*b.vel[m][j];
        for(int k=0;k<3;k++){
            z+=inv*d.grad[k][i][j]*(a.h[k][m]*b.gamma[m][i][j]+b.h[k][m]*a.gamma[m][i][j]);
            z-=2*d.h[i][j]*a.gamma[k][j][m]*b.gamma[m][i][k];
        }
    }
    return z*inv;
}

extern "C" void mixed(int n,int angles,double T,double width,int tilt,
                      const double *nodes,const double *weights,double *out) {
    const V axis=tilt?scale(V{1,2,3},1/std::sqrt(14.)):Y;
    const double pi=std::acos(-1.);
    double left=0,right=0;
    // Prolate spheroidal coordinates. Only the intersection of the two
    // expanding shells contributes. Split at t=1.5 when the lower limit changes.
    for(int block=0;block<2;block++){
        double lo=block?1.5:.5, hi=block?T:std::min(T,1.5);
        if(hi<=lo)continue;
        for(int l=0;l<n;l++){
            double t=lo+(hi-lo)*nodes[l], rmax=1+t;
            double rmin=std::max({0.,t-1,3-rmax});
            double wt=(hi-lo)*weights[l], delay=(T-t)/width;
            for(int i=0;i<n;i++){
                double ra=rmin+(rmax-rmin)*nodes[i];
                double rb0=std::max({0.,t-1,3-ra});
                double w1=wt*(rmax-rmin)*weights[i]*ra;
                auto ka=kernels(ra*ra,t);
                for(int j=0;j<n;j++){
                    double rb=rb0+(rmax-rb0)*nodes[j];
                    double x=(ra*ra-rb*rb)/6;
                    double r=std::sqrt(std::max(0.,ra*ra-(x+1.5)*(x+1.5)));
                    auto kb=kernels(rb*rb,t);
                    double w=w1*(rmax-rb0)*weights[j]*rb*(2*pi/angles)/3;
                    for(int m=0;m<angles;m++) {
                        double theta=(2*pi/angles)*(m+.5);
                        double y=r*std::cos(theta), z=r*std::sin(theta);
                        double dist2=x*x+z*z+(std::abs(y)-1.5)*(std::abs(y)-1.5);
                        if(dist2>(T-t+width)*(T-t+width))continue;
                        Wave a=incident({x+1.5,y,z},Z,ka), b=incident({x-1.5,y,z},axis,kb);
                        for(int side:{-1,1}){
                            V rx=scale({x,y-side*1.5,z},1/width);
                            double s=dot(rx,rx);
                            if(std::abs(std::sqrt(s)-delay)>=1) continue;
                            Field d=tensor(rx,Z,kernels(s,delay).C);
                            (side<0?left:right)+=w*pairK(a,b,d,1/width);
                        }
                    }
                }
            }
        }
    }
    out[0]=left;out[1]=right;
}

// Samples for independent time-zero, derivative and wave-equation checks.
extern "C" void inspect(const double *u,double *out){
    V x{u[0],u[1],u[2]};
    auto k=kernels(dot(x,x),u[3]); const V axis=scale(V{1,2,3},1/std::sqrt(14.));
    for(auto f:{tensor(x,axis,k.S),tensor(x,axis,k.C)}){
        for(auto &row:f.h)for(auto x:row)*out++=x;
        for(auto &p:f.grad)for(auto &row:p)for(auto x:row)*out++=x;
    }
}

// Independent quadrature centered on each receiver. Its radial interval
// always follows the backward test shell, including at high compression.
extern "C" void centered(int n,int angles,double T,double width,int tilt,
                         const double *nodes,const double *weights,double *out) {
    const V axis=tilt?scale(V{1,2,3},1/std::sqrt(14.)):Y;
    const double pi=std::acos(-1.);
    out[0]=out[1]=0;
    if(T<=.5) return;
    for(int l=0;l<n;l++) {
        double t=.5+(T-.5)*nodes[l], delay=(T-t)/width;
        double lower=std::max(0.,delay-1), upper=delay+1;
        for(int j=0;j<n;j++){
            double rr=lower+(upper-lower)*nodes[j], r=width*rr;
            auto D=kernels(rr*rr,delay).C;
            double weight=(T-.5)*weights[l]*(upper-lower)*weights[j]*width*r*r;
            for(int i=0;i<n;i++) {
                double u=2*nodes[i]-1, radial=r*std::sqrt(1-u*u);
                double y=1.5+r*u;
                if(y*y+radial*radial+2.25>(t+1)*(t+1))continue;
                for(int m=0;m<angles;m++) {
                    double ang=(2*pi/angles)*(m+.5);
                    double x=radial*std::cos(ang), z=radial*std::sin(ang);
                    double ra=y*y+z*z+(x+1.5)*(x+1.5);
                    double rb=y*y+z*z+(x-1.5)*(x-1.5);
                    if(std::abs(std::sqrt(ra)-t)>=1 || std::abs(std::sqrt(rb)-t)>=1)continue;
                    auto ka=kernels(ra,t),kb=kernels(rb,t);
                    for(int side:{-1,1}){
                        Wave a=incident({x+1.5,side*y,z},Z,ka), b=incident({x-1.5,side*y,z},axis,kb);
                        Field d=tensor(scale({x,side*r*u,z},1/width),Z,D);
                        out[(side+1)/2]+=2*weights[i]*(2*pi/angles)*weight*pairK(a,b,d,1/width);
                    }
                }
            }
        }
    }
}
