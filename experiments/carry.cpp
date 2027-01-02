// Reciprocal rigid-body loads. No bit tests between clock edges.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
using Vec = std::vector<double>;
constexpr double pi=3.141592653589793, K=1e-5, B=9.723e-6, L=pi/8;
struct State { Vec q,v,h; };
struct Line {
    int n, control;
    double rc;
    Vec x,y,m,force;
    double work=0,heat=0;
    Line(int size,int mode,double tau):n(size),control(mode),rc(tau),
      x(n*8),y(n*8),m(n*8),force(n) {
        for (int j=0;j<n*8;++j) m[j]=(mode==2 ? .25 : (j%2 ? .05 : .45));
    }
    void loads(const Vec& q) {
        std::fill(force.begin(),force.end(),0.);
        if(control==1) return;
        for(int i=0;i<n*8;i++) {
            double a=q[i/8]+(i%8)*pi/4;
            x[i]=.1*std::sin(a);
            y[i]=.1*std::cos(a);
        }
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) {
            // Delete both directions of the first inter-stage edge only.
            if(control==4 && i==9 && j==10) continue;
            double f=0.,g=0.;
            for(int a=8*i;a<8*i+8;a++) for(int b=8*j;b<8*j+8;b++) {
                double dx=.25*(j-i)+x[b]-x[a],dy=y[b]-y[a];
                double s=dx*dx+dy*dy;
                double w=(6.67430e-11/K)*m[a]*m[b]/(s*std::sqrt(s));
                f+=w*(y[a]*dx-x[a]*dy);
                g+=w*(x[b]*dy-y[b]*dx);
            }
            force[i]+=f;
            force[j]+=g;
        }
    }
    static double track(double q) {
        return std::clamp(500*std::erf(1000*std::sqrt(2.)*std::tan(2*q)),-20.,20.);
    }
    void flow(State& out,const State& base,const State& mid,const Vec& op,
              double dt,bool measure) {
        loads(mid.q);
        double e=std::exp(-dt),f=std::exp(-dt/rc);
        for(int i=0;i<n;i++) {
            bool clear=op[i]==2, sense=!clear && op[i]!=0;
            double z=std::tanh(mid.h[i]);
            double target=clear?0:(sense ? op[i]*track(mid.q[i]) : 16*z);
            double cmd=clear?0:(sense ? B : L*z);
            double q=base.q[i], v=base.v[i], d=q-cmd-force[i], r=(d+v)*dt;
            out.q[i]=cmd+force[i]+(d+r)*e;
            out.v[i]=(v-r)*e;
            out.h[i]=target+(base.h[i]-target)*f;
            if(measure) {
                work+=K*cmd*(out.q[i]-q);
                // Heat for the exact critically damped step with frozen force.
                double u=out.q[i]-cmd-force[i];
                heat+=.5*K*(v*v+d*d-out.v[i]*out.v[i]-u*u);
            }
        }
    }
    void run(const Vec& bits,const std::vector<Vec>& rows,int steps) {
        State s{Vec(n),Vec(n),bits},next=s,mid=s;
        for(auto& h:s.h) h=h?16:-16;
        Vec hold(n),clear(n,2),reads,writes;
        auto phase=[&](const Vec& op){
            for(int i=0;i<steps;i++) {
                flow(mid,s,s,op,17./steps,false);
                flow(next,s,mid,op,34./steps,true);
                std::swap(s,next);
            }
        };
        auto settle=[&](const Vec& op){
            for(int i=0;i<n;i++) s.q[i]=op[i]?B:L*std::tanh(s.h[i]);
            loads(s.q);
            for(int i=0;i<n;i++) s.q[i]+=force[i];
        };
        phase(hold);
        int tick=0;
        for(const auto& row:rows) {
            if(control==3 && tick==16) control=4;
            ++tick;
            if(steps) phase(row); else settle(row);
            for(int i=0;i<n;i++) if(row[i]) {
                reads.push_back(s.q[i]);
                if(!steps) s.h[i]=row[i]*track(s.q[i]);
            }
            if(steps) phase(hold); else settle(hold);
            for(int i=0;i<n;i++) if(row[i]) writes.push_back(s.q[i]);
        }
        auto print=[](const Vec& u){for(double a:u) std::cout<<a<<' ';};
        print(reads); print(writes); print(s.q);
        if(steps) {
            double before=work;
            phase(clear);
            std::cout<<before<<' '<<work<<' '<<heat<<' ';
            print(s.q);
        }
        std::cout<<'\n';
    }
};
#ifndef LINE_FORCES
int main() {
    std::cout<<std::setprecision(16);
    int n,count,steps,mode;
    double tau;
    if(!(std::cin>>n>>count>>steps>>mode>>tau)) return 1;
    std::vector<Vec> rows(count,Vec(n));
    for(auto& row:rows) for(double& v:row) std::cin>>v;
    Vec bits(n);
    while(std::cin>>bits[0]) {
        for(int i=1;i<n;i++) if(!(std::cin>>bits[i])) return 2;
        Line(n,mode,tau).run(bits,rows,steps);
    }
}
#endif
