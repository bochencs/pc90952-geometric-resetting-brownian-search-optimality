// Compile without fast-math, with -ffp-contract=off. Read tables.py on stdin.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using namespace std;

struct Ball {
    double m, r;
    Ball(double m=0, double r=0): m(m),r(r) {}
    double lo() const { return m-r; }
    double hi() const { return m+r; }
    double mag() const { return abs(m)+r; }
};
constexpr double pad = 0x1p-48;
Ball rounded(double m, double rad) {
    return {m, (1+pad)*(rad+pad*abs(m))+1e-270};
}
Ball operator+(Ball x,Ball y){return rounded(x.m+y.m,x.r+y.r);}
Ball operator-(Ball x,Ball y){return rounded(x.m-y.m,x.r+y.r);}
Ball operator*(Ball x,Ball y){return rounded(x.m*y.m,x.r*y.mag()+abs(x.m)*y.r);}
Ball operator/(Ball x,Ball y){
    if (!(abs(y.m)>y.r)) return {0,INFINITY};
    double q=x.m/y.m;
    return rounded(q,(x.r+abs(q)*y.r)/(abs(y.m)-y.r));
}
template<int N> struct Jet {
    Ball w[N+1];
    Ball& operator[](int k) {return w[k];}
    Jet<N> operator-(Jet<N> b) const {
        for(int i=0;i<=N;i++) b[i]=w[i]-b[i];
        return b;
    }
    Jet<N> operator*(const Jet<N>& b) const {
        Jet<N> f;
        for(int i=0;i<=N;i++)
            for(int j=0;j<=i;j++) f[i]=f[i]+w[j]*b.w[i-j];
        return f;
    }
    Jet<N> operator/(const Jet<N>& b) const {
        Jet<N> f;
        for(int i=0;i<=N;i++){
            Ball x=w[i];
            for(int j=1;j<=i;j++) x=x-b.w[j]*f[i-j];
            f[i]=x/b.w[0];
        }
        return f;
    }
};
enum Id {A,S,T,X,Y,Z,L,R};
Ball table[769][8][33];
constexpr double errors[]={1e-14,1e-12,1e-10,1e-8,1e-6};
template<int N> Jet<N> coeff(Id i,Ball t) {
    int index = int(round(16*t.m));
    assert(abs(index)<=384);
    Ball z=t-index*0.0625;
    assert(z.mag()<0.099);
    auto& a=table[index+384][i];
    Jet<N> f;
    for(int k=32;k>=0;k--){
        for(int j=N;j>=1;j--) f[j]=z*f[j]+f[j-1];
        f[0]=z*f[0]+a[k];
    }
    for(int j=0;j<=N;j++) f[j]=f[j]+Ball(0,errors[j]);
    return f;
}
const Ball G(1.7889124829163964,1e-14);
double minb=1e10;
template<int N,bool param=false> Ball integrand(Ball v,Ball c){
    auto ell=coeff<N>(L,c);
    Ball u=v+ell[0], w=v+c;
    auto old=[&](Id i){
        Jet<N> ans;
        if constexpr (param) ans[0]=coeff<0>(i,v)[0];
        else ans=coeff<N>(i,v);
        return ans;
    };
    auto next=[&](Id i){
        auto ans=coeff<N>(i,u);
        if constexpr (param){
            static_assert(N==2);
            ans[2]=ell[2]*ans[1]+ell[1]*ell[1]*ans[2];
            ans[1]=ell[1]*ans[1];
        }
        return ans;
    };
    auto b=old(X)-coeff<N>(S,w)*next(X);
    auto a=coeff<N>(A,w);
    for(int j=0;j<=N;j++) b[j]=b[j]+a[j];
    minb=min(minb,b[0].lo());
    assert(b[0].lo()>0);
    auto n=old(Y)-coeff<N>(T,w)*next(Y);
    return (old(Z)-next(Z)-n*n/b)[N];
}
// Composite Simpson, with the fourth derivative on each panel.
Ball value(double c,int left,int rate) {
    Ball sum;
    double step=1./rate;
    for(int i=left*rate;i<8*rate;i++){
        double mid=(i+0.5)*step;
        auto error=integrand<4>(Ball(mid,step/2),c);
        auto y=integrand<0>(i*step,c)+4*integrand<0>(mid,c)+integrand<0>((i+1)*step,c);
        sum=sum+y/6+Ball(0,0.00834*step*step*step*step*error.mag());
    }
    return step*sum-coeff<0>(L,c)[0]*G;
}
Ball curvature(Ball c,int left,int rate) {
    Ball sum;
    for(int i=left*rate;i<8*rate;i++)
        sum=sum+integrand<2,true>(Ball((i+0.5)/rate,0.5/rate),c);
    return sum/rate-coeff<2>(L,c)[2]*G;
}
void short_times(){
    Ball ratio(0.608417076047242,1e-14);
    double margin=1e6;
    minb=1e10;
    for(int j=-225;j< -48;j++){
        bool extreme=j== -225;
        Ball c((j+.5)/16,.5/16);
        Ball r=extreme? Ball(.5e-6,.5e-6):coeff<0>(R,c)[0];
        Ball ar=ratio*r;
        Ball ell=extreme?ar:coeff<0>(L,c)[0];
        Ball factor=ratio*(1-ar/2+ar*ar/3+Ball(0,1e-5));
        Ball path=Ball(.5,.5)*ell;
        Ball sum;
        for(int i=-7*128;i<8*128;i++){
            Ball v((i+.5)/128,.5/128), u=v+ell,w=v+c;
            Ball A_over_r=extreme?coeff<0>(R,v)[0]*(Ball(1,1e-14)):coeff<0>(A,w)[0]/r;
            Ball loss=extreme?Ball(0,1e-30):(1-coeff<0>(S,w)[0])/r;
            Ball loss_root=extreme?Ball(0,1e-30):(1-coeff<0>(T,w)[0])/r;
            Ball b=A_over_r+loss*coeff<0>(X,u)[0]-factor*coeff<1>(X,v+path)[1];
            Ball n=loss_root*coeff<0>(Y,u)[0]-factor*coeff<1>(Y,v+path)[1];
            minb=min(minb,b.lo());
            assert(b.lo()>0);
            sum=sum-factor*coeff<1>(Z,v+path)[1]-n*n/b;
        }
        Ball y=sum/128-factor*G;
        assert(y.lo()>.52);
        margin=min(margin,y.lo());
    }
    printf("short margin %.8g min b %.8g\n",margin,minb);
}
int main(int argc,char** argv){
    for(auto& row:table) for(auto& column:row) for(auto& x:column)
        assert(scanf("%lf%lf",&x.m,&x.r)==2);
    double ripple=0;
    for(int i=-8*65536;i< -7*65536;i++){
        Ball v((i+.5)/65536,.5/65536);
        Ball dprime=(3*coeff<0>(R,v/2)[0])/4-(3*coeff<0>(R,v/(-5))[0])/10;
        auto check=dprime-coeff<1>(X,v)[1]+coeff<0>(R,v)[0]/Ball(.608417076047242,1e-14);
        assert(check.mag()<1e-5);
        ripple=max(ripple,check.mag());
    }
    printf("ripple derivative bound %.8g\n",ripple);
    short_times();
    // Around c=0 certify strict convexity, then interpolate from endpoints elsewhere.
    double margin=1e6;
    for(int i=-32;i<32;i++){
        auto cur=curvature(Ball((i+.5)/2048, .5/2048),-8,1024);
        assert(cur.lo()>.018);
        margin=min(margin,cur.lo());
    }
    printf("central margin %.8g min b %.8g\n",margin,minb); fflush(stdout);
    for(auto block:{pair<int,int>{-3,-1},{-1,0},{0,1},{1,4},{4,12}}){
        double start=block.first, stop=block.second;
        if(start==0) start=1./64;
        if(stop==0) stop=-1./64;
        minb=1e10;
        margin=1e6;
        int j=0;
        for(double l=start;l<stop;){
            double width=abs(l)<.15?1./256:(abs(l)<.75?1./64:1./16);
            double r=min(stop,l+width);
            int left=-7-int(ceil(max(r,0.)));
            auto endpoint=[&](double x){
                return value(x,left,64)+coeff<0>(R,x+left)[0];
            };
            auto m=curvature(Ball((l+r)/2,(r-l)/2),left,128);
            double lower=min(endpoint(l).lo(),endpoint(r).lo())-max(0.,m.hi()+.0005)*width*width/4;
            margin=min(margin,lower);
            assert(lower>1.29e-5);
            l=r;
            ++j;
        }
        printf("block %g %g in %d margin %.8g min b %.8g\n",start,stop,j,margin,minb); fflush(stdout);
    }
}
