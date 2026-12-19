// Synthetic parcel check for the extremal-pairing result.
// Compile with g++ -std=c++17 -O2 demo.cpp -o demo
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <random>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

using namespace std;
using Vec=vector<double>;
struct Path { double barrier, increment; };
double width(const Vec& radii) {
    if(radii.empty()) return NAN;
    double m=0, v=0;
    for(double x:radii)m+=x;
    m/=radii.size();
    for(double x:radii)v+=(x-m)*(x-m);
    return sqrt(v/radii.size());
}
// sign=1 maximizes number at/below cutoff, sign=-1 minimizes it.
// For cutoff<0, sign=1 maximizes width, sign=-1 minimizes width.
Vec arrange(Vec initial,vector<Path> paths,Vec newcomers,int sign,double cutoff=-1) {
    sort(initial.begin(),initial.end());
    sort(paths.begin(),paths.end(),[](Path p,Path q){return p.barrier<q.barrier;});
    multiset<double> available;
    size_t j=0;
    for(double a: initial) {
        while(j<paths.size() && paths[j].barrier<a)available.insert(paths[j++].increment);
        if(available.empty())throw runtime_error("no feasible arrangement");
        auto it=available.begin();
        if(cutoff<0) {
            if(sign<0)it=prev(available.end());
        } else {
            auto split=available.upper_bound(cutoff*cutoff-a);
            if(sign>0)it=(split==available.begin()?prev(available.end()):prev(split));
            else it=(split==available.end()?available.begin():split);
        }
        newcomers.push_back(sqrt(a+*it));
        available.erase(it);
    }
    return newcomers;
}
int below(const Vec& v,double r) {
    return count_if(v.begin(),v.end(),[&](double x){return x<=r;});
}
void run(int c) {
    constexpr int N=8192;
    mt19937_64 rng(1000003ULL*6320);
    normal_distribution<double> normal;
    auto uniform=[&](){return generate_canonical<double,53>(rng);};
    const double e=.3*(c%4);
    bool mixed=c>=4;
    Vec a(N),s(N),start(N),barrier(N);
    vector<bool> continuous(N,true);
    for(int i=0;i<N;++i)start[i]=a[i]=pow(8+.4*normal(rng),2);
    for(int t=0;t<600;++t) {
        double common=normal(rng);
        bool event=uniform()<.03*e;
        for(int i=0;i<N;++i) {
            double noise=mixed?normal(rng):common;
            double dry=event*(mixed?(uniform()<.2?5:0):1.);
            s[i]=.91*s[i]+.00045*noise+.00009-.006*dry;
            if(dry>0 && uniform()<.06*dry){a[i]=0;continuous[i]=false;}
            if(!a[i] && s[i]>.0025 && uniform()<.1)a[i]=1;
            if(a[i]>0)a[i]=max(0.,a[i]+200*s[i]);
            if(!a[i])continuous[i]=false;
            barrier[i]=max(barrier[i],start[i]-a[i]);
        }
    }
    Vec initial,actual,newcomers;
    vector<Path> paths;
    for(int i=0;i<N;++i)if(a[i]>0) {
        actual.push_back(sqrt(a[i]));
        if(continuous[i]) {
            initial.push_back(start[i]);
            paths.push_back({barrier[i],a[i]-start[i]});
        } else newcomers.push_back(sqrt(a[i]));
    }
    cout<<c<<' '<<initial.size()<<' '<<newcomers.size();
    if(actual.empty()){cout<<" empty\n";return;}
    double w=width(actual),lo=width(arrange(initial,paths,newcomers,-1)),hi=width(arrange(initial,paths,newcomers,1));
    int count=below(actual,10);
    int low=below(arrange(initial,paths,newcomers,-1,10),10);
    int high=below(arrange(initial,paths,newcomers,1,10),10);
    if(lo>w+1e-10 || hi<w-1e-10 || low>count || high<count)throw runtime_error("bound failed");
    cout<<' '<<lo<<' '<<w<<' '<<hi<<' '<<low<<' '<<count<<' '<<high<<'\n';
}
int main(){
    cout<<setprecision(11)<<"case continuing reactivated sd_min sd_actual sd_max count10_min count10_actual count10_max\n";
    for(int c=0;c<8;c++)run(c);
}
