// Two coordinate systems and two quadrature layouts for a polarization test.
// Compiled as one standalone shared library. The earlier S,C kernels, TT
// derivatives and synchronous contraction are reused without modification.
#include "interaction.cpp"

namespace {
constexpr V X={1,0,0};
inline Wave difference(Wave a, const Wave& b){
    const double norm=1/std::sqrt(3.);
    for(int i=0;i<3;i++) for(int j=0;j<3;j++){
        a.h[i][j]=norm*(a.h[i][j]-b.h[i][j]);
        a.vel[i][j]=norm*(a.vel[i][j]-b.vel[i][j]);
        for(int k=0;k<3;k++) a.gamma[i][j][k]=norm*(a.gamma[i][j][k]-b.gamma[i][j][k]);
    }
    return a;
}
inline Wave mode(V x,Kernels k, int code) {
    // 0: D. 1: negative yz shear (T_{y-z} - T_{y+z})/sqrt(3).
    // 2: positive xz shear. 3-6: unit axes with squared z component 1/3.
    if(code==0)return difference(incident(x,X,k), incident(x,Y,k));
    if(code==1)return difference(incident(x,scale({0,1,-1},1/std::sqrt(2.)),k),
                                 incident(x,scale({0,1,1},1/std::sqrt(2.)),k));
    if(code==2)return difference(incident(x,scale({1,0,1},1/std::sqrt(2.)),k),
                                 incident(x,scale({1,0,-1},1/std::sqrt(2.)),k));
    V e=code%2?X:Y;
    e=add(scale(e,std::sqrt(2./3)),scale(Z,(code<5?1:-1)/std::sqrt(3.)));
    return incident(x,e,k);
}
inline double grad(const Wave& a,int k,int i,int j){
    return a.gamma[i][k][j]+a.gamma[j][k][i];
}
// Coefficient of the product of the two incoming amplitudes in the
// harmonic reduction, after integration by parts once on the principal term.
inline double harmonic(const Wave& a,const Wave& b,const Field& d,double inv) {
    double z=0;
    for(int i=0;i<3;i++) for(int j=0;j<3;j++) for(int m=0;m<3;m++){
        z-=d.h[i][j]*a.vel[i][m]*b.vel[m][j];
        for(int k=0;k<3;k++) {
            z+=2*d.h[i][j]*(grad(a,k,m,i)*grad(b,k,m,j)-a.gamma[i][k][m]*b.gamma[j][k][m]);
            z-=.5*inv*d.grad[k][i][j]*(a.h[k][m]*grad(b,m,i,j)+b.h[k][m]*grad(a,m,i,j));
        }
    }
    return inv*z;
}
}

// Receiver-centered grid for the harmonic equation. side = +/-1.
// self=1 places both modes on the left source for the same-site coefficient.
// For self=1 the polar axis points from source to receiver, making the
// azimuthal dependence a trigonometric polynomial of degree at most 11.
extern "C" double receiver(int n,int angles,double T,double width,int codeA,int codeB,
                           int side,int self,const double *nodes,const double *weights){
    const double start=self?0.:.5;
    if(T<=start)return 0.;
    const double twoPi=2*std::acos(-1.),inv=1/width;
    const V axis=self?scale({1,double(side),0},1/std::sqrt(2.)):Y;
    const V transverse=cross(axis,Z);
    double sum=0;
    for(int l=0;l<n;l++){
        const double t=start+(T-start)*nodes[l], delay=(T-t)*inv;
        const double lower=std::max(0.,delay-1),upper=delay+1;
        for(int j=0;j<n;j++){
            const double rr=lower+(upper-lower)*nodes[j], r=width*rr;
            auto D=kernels(rr*rr,delay).C;
            const double wr=(T-start)*weights[l]*(upper-lower)*weights[j]*width*r*r;
            // Clip the polar interval to the support of the incident waves.
            const double R=1.5*std::sqrt(2.);
            const double minRa=std::max(0.,t-1), maxRa=t+1;
            const double low=self?std::max(-1.,(minRa*minRa-r*r-R*R)/(2*r*R)):-1.;
            const double high=self?std::min(1.,(maxRa*maxRa-r*r-R*R)/(2*r*R)):1.;
            if(high<=low)continue;
            for(int i=0;i<n;i++){
                const double u=low+(high-low)*nodes[i], radial=r*std::sqrt(std::max(0.,1-u*u));
                if(!self && r*r+R*R+side*3*r*u>(t+1)*(t+1))continue;
                const double wt=weights[i]*(high-low)*twoPi/angles*wr;
                for(int m=0;m<angles;m++){
                    const double phi=(m+.5)*twoPi/angles;
                    const V v=add(scale(axis,r*u),add(scale(transverse,radial*std::cos(phi)),
                                                        scale(Z,radial*std::sin(phi))));
                    const V ra=add(v,{1.5,side*1.5,0});
                    const V rb=self?ra:add(v,{-1.5,side*1.5,0});
                    const double a=dot(ra,ra), b=dot(rb,rb);
                    if(std::abs(std::sqrt(a)-t)>=1 || std::abs(std::sqrt(b)-t)>=1)continue;
                    auto ka=kernels(a,t);
                    auto kb=self?ka:kernels(b,t);
                    auto A=mode(ra,ka,codeA), B=mode(rb,kb,codeB);
                    auto test=tensor(scale(v,inv),Z,D);
                    sum+=wt*harmonic(A,B,test,inv);
                }
            }
        }
    }
    return sum;
}

// Source-centered prolate coordinates for the synchronous equation.
// The receiver location is fixed. The azimuthal interval is restricted to
// the support of the propagated receiver, on both sides of the xy plane.
extern "C" double source_pair(int n,int angles,double T,double width,int codeA,int codeB,
                              int side,int self,const double *nodes,const double *weights){
    if(T<=.5 || self)return 0.;
    // For T <= 2 - width, every intersection has side*y >= B+t >= 0.
    // This additional bound removes the vanishing integration volume at
    // first contact without sampling unsupported points on a fixed box.
    const double B0=1.5-width-T;
    const bool early=T<=2-width;
    const double start=early?(1.25+B0*B0)/(2-2*B0):.5;
    if (T<=start || angles!=n)return 0.;
    double sum=0;
    for(int block=0;block<2;block++){
        double lo=block?1.5:start, hi=block?T:std::min(T,1.5);
        if(hi<=lo)continue;
        for(int l=0;l<n;l++){
            double t=lo+(hi-lo)*nodes[l], rmax=1+t;
            double rmin=std::max({0.,t-1,3-rmax});
            const double minSum=2*(2.25+(B0+t)*(B0+t));
            if(early) rmin=std::max(rmin,std::sqrt(std::max(0.,minSum-rmax*rmax)));
            double wt=(hi-lo)*weights[l], delay=(T-t)/width;
            for(int i=0;i<n;i++){
                double ra=rmin+(rmax-rmin)*nodes[i];
                double rb0=std::max({0.,t-1,3-ra});
                if(early) rb0=std::max(rb0,std::sqrt(std::max(0.,minSum-ra*ra)));
                double w1=wt*(rmax-rmin)*weights[i]*ra;
                auto ka=kernels(ra*ra,t);
                for(int j=0;j<n;j++){
                    double rb=rb0+(rmax-rb0)*nodes[j];
                    double x=(ra*ra-rb*rb)/6;
                    double r=std::sqrt(std::max(0.,ra*ra-(x+1.5)*(x+1.5)));
                    if(r==0)continue;
                    double q=x*x+r*r+2.25;
                    double inner=std::max(0.,T-t-width), outer=T-t+width;
                    double cmax=std::min(1.,(q-inner*inner)/(3*r));
                    double cmin=std::max(-1.,(q-outer*outer)/(3*r));
                    if(cmax<=cmin)continue;
                    double first=std::acos(cmax), span=std::acos(cmin)-first;
                    auto kb=kernels(rb*rb,t);
                    double w=w1*(rmax-rb0)*weights[j]*rb*span/3;
                    for(int m=0;m<angles;m++) {
                        double theta=first+nodes[m]*span;
                        double y=side*r*std::cos(theta), z=r*std::sin(theta);
                        for(double zz:{z,-z}){
                            auto A=mode({x+1.5,y,zz},ka,codeA),B=mode({x-1.5,y,zz},kb,codeB);
                            V rx=scale({x,y-side*1.5,zz},1/width);
                            Field d=tensor(rx,Z,kernels(dot(rx,rx),delay).C);
                            sum+=weights[m]*w*pairK(A,B,d,1/width);
                        }
                    }
                }
            }
        }
    }
    return sum;
}

// Source-centered spherical coordinates for the same-site synchronous check.
// Polar direction is the line between the source and receiver.
extern "C" double source_self(int n,int angles,double T,double width,int codeA,int codeB,
                              int side,int self,const double *nodes,const double *weights){
    if(!self || T<=0)return 0.;
    const double twoPi=2*std::acos(-1.),inv=1/width;
    const double R=1.5*std::sqrt(2.);
    const V axis=scale({1,double(side),0},1/std::sqrt(2.));
    const V transverse=cross(axis,Z);
    double sum=0;
    for(int l=0;l<n;l++){
        double t=T*nodes[l], delay=T-t;
        double inner=std::max(0.,delay-width), outer=delay+width;
        double lower=std::max(0.,t-1), upper=t+1;
        for(int j=0;j<n;j++){
            double r=lower+(upper-lower)*nodes[j], q=r*r+R*R;
            double low=std::max(-1.,(q-outer*outer)/(2*r*R));
            double high=std::min(1.,(q-inner*inner)/(2*r*R));
            if(high<=low)continue;
            auto pulse=kernels(r*r,t);
            const double wr=T*weights[l]*(upper-lower)*weights[j]*r*r;
            for(int i=0;i<n;i++){
                double u=low+(high-low)*nodes[i], radial=r*std::sqrt(std::max(0.,1-u*u));
                auto d=kernels((q-2*r*R*u)*inv*inv,delay*inv).C;
                double wt=weights[i]*(high-low)*twoPi/angles*wr;
                for(int m=0;m<angles;m++){
                    double phi=(m+.5)*twoPi/angles;
                    const V v=add(scale(axis,r*u),add(scale(transverse,radial*std::cos(phi)),
                                                      scale(Z,radial*std::sin(phi))));
                    auto A=mode(v,pulse,codeA),B=mode(v,pulse,codeB);
                    auto test=tensor(scale(add(v,scale(axis,-R)),inv),Z,d);
                    sum+=wt*pairK(A,B,test,inv);
                }
            }
        }
    }
    return sum;
}

// Single source and receiver, width 7/8. Coordinates u,v run over the
// contact triangle. Split time at both changes of radial branch.
extern "C" double triangle(int n,double delta,const double *nodes,const double *weights){
    const double d=std::sqrt(4.5),L=.875,T=d-1-L+delta;
    const V axis=scale({1,1,0},1/std::sqrt(2.)),transverse=cross(axis,Z);
    const double twoPi=2*std::acos(-1.);
    assert(delta>0 && T<.75);
    double sum=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        double u=nodes[i],v=nodes[j]*(1-u);
        double time[]={0,delta*u/2,T-delta*v/2,T};
        for(int block=0;block<3;block++)for(int l=0;l<n;l++){
            double dt=time[block+1]-time[block],t=time[block]+dt*nodes[l];
            double r=1+t-delta*u,c=L+T-t-delta*v;
            double x=(r*r-c*c+d*d)/(2*d),rho=std::sqrt(r*r-x*x);
            auto p=kernels(r*r,t);
            auto q=kernels(c*c/(L*L),(T-t)/L).C;
            for(int m=0;m<12;m++){
                double phi=twoPi*(m+.5)/12;
                auto pos=add(scale(axis,x),add(scale(transverse,rho*std::cos(phi)),
                                              scale(Z,rho*std::sin(phi))));
                auto A=mode(pos,p,0),B=mode(pos,p,1);
                auto test=tensor(scale(add(pos,scale(axis,-d)),1/L),Z,q);
                sum+=pairK(A,B,test,1/L)*r*c/d*dt*weights[l]*weights[i]*weights[j]*(1-u);
            }
        }
    }
    return sum*delta*delta*twoPi/12;
}
