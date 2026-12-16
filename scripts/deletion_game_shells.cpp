// Count exact shell sums over 0, 1, 2 and 3 distinct edge flips after
// deleting each vertex.  No sampling or training enters these four costs.
// Build with g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

using U=std::uint32_t;
using W=std::uint64_t;
using Board=std::array<U,22>;
using Sum=std::array<std::int64_t,4>;
struct Task {int n,rep,arm,record; Board a;};
struct State {U x; int v;};
struct Rule {int m=0; std::vector<State> close;};

// List all restriction spins within ten. Reversal is fixed by pinning
// the last surviving vertex to +1, and the removed spin is also +1.
std::array<Rule,22> states(const Task& task) {
    int n=task.n;
    const auto& a=task.a;
    std::array<Rule,22> out;
    int best=0;
    const U mask=(1u<<n)-1;
    for(U x=0;x<(1u<<(n-1));++x) {
        int q=n*(n-1)/2;
        for(int j=1;j<n;++j)
            q-=2*__builtin_popcount((a[j]^x^(-((x>>j)&1u)))&((1u<<j)-1));
        best=std::max(best,std::abs(q));
        U available=(~x)&mask;
        if((x>>(n-2))&1u) available&=~(1u<<(n-1));
        while(available) {
            int i=__builtin_ctz(available);
            available&=available-1;
            auto& r=out[i];
            int v=q-(n-1)+2*__builtin_popcount((a[i]^x)&~(1u<<i));
            if(std::abs(v)<r.m-10) continue;
            r.m=std::max(r.m,std::abs(v));
            r.close.push_back({x,v});
        }
    }
    assert(best==task.record);
    for(int i=0;i<n;++i) {
        auto& r=out[i];
        assert(r.m>10);
        auto end=std::remove_if(r.close.begin(),r.close.end(),
                   [&](State s){return std::abs(s.v)<r.m-10;});
        r.close.erase(end,r.close.end());
        std::sort(r.close.begin(),r.close.end(),[](State a,State b){
            return std::abs(a.v)>std::abs(b.v);
        });
    }
    return out;
}

struct Incidence {
    int words;
    std::vector<W> sets;
    std::vector<int> gap;
    std::array<int,7> stop{};
    const W* at(int e) const {return sets.data()+e*words;}
    int pair(int e,int f,int r) const {
        auto a=at(e), b=at(f);
        for(int z=0;z<stop[4-r];++z) {
            W w=a[z]&b[z];
            if(w) return std::max(r,4-gap[64*z+__builtin_ctzll(w)]);
        }
        return r;
    }
    int triple(int e,int f,int k,int r) const {
        auto a=at(e), b=at(f), c=at(k);
        for(int z=0;z<stop[6-r];++z) {
            W w=a[z]&b[z]&c[z];
            if(w) return std::max(r,6-gap[64*z+__builtin_ctzll(w)]);
        }
        return r;
    }
};

Sum sums(const Task& t,int i,const Rule& a,bool check) {
    const int n=t.n,d=(n-1)*(n-2)/2,m=a.m;
    Incidence inc;
    inc.words=(int(a.close.size())+63)/64;
    inc.sets.resize(d*inc.words);
    int row=0;
    std::vector<int> first(d,0);
    std::vector<std::pair<int,int>> edges;
    for(int u=0;u<n;++u) if(i!=u)
        for(int v=u+1;v<n;++v) if(v!=i) edges.emplace_back(u,v);
    assert(int(edges.size())==d);
    for(auto [x,b]:a.close) {
        int g=(m-std::abs(b))/2;
        assert(0<=g && g<=5 && m-std::abs(b)==2*g);
        inc.gap.push_back(g);
        for(int k=g+1;k<=6;++k) inc.stop[k]=row/64+1;
        for(int e=0;e<d;++e) {
            auto [u,v]=edges[e];
            bool bad=((t.a[u]>>v)^(x>>u)^(x>>v)^U(b<0))&1u;
            if(bad) {
                first[e]=std::max(first[e],2-g);
                inc.sets[e*inc.words+row/64]|=W(1)<<(row%64);
            }
        }
        ++row;
    }
    std::vector<int> second(d*d);
    Sum out{m,0,0,0};
    for(int e=0;e<d;++e) {
        out[1]+=m-2+2*first[e];
        for(int f=e+1;f<d;++f) {
            int r=inc.pair(e,f,std::max(first[e],first[f]));
            second[e*d+f]=r;
            out[2]+=m-4+2*r;
        }
    }
    for(int e=0;e<d;++e) for(int f=e+1;f<d;++f) {
        int initial=second[e*d+f];
        for(int k=f+1;k<d;++k) {
            int r=inc.triple(e,f,k,std::max({initial,second[e*d+k],second[f*d+k]}));
            out[3]+=m-6+2*r;
        }
    }
    if(check) {
        // Direct score of a nonconsecutive subset of each size on all
        // restriction spins. This neither uses nor filters by the old gap.
        int e=0,f=d/2,k=d-1;
        int r2=second[e*d+f];
        int r3=inc.triple(e,f,k,std::max({r2,second[e*d+k],second[f*d+k]}));
        Board b=t.a;
        for(int j=0;j<4;++j) {
            if(j) {
                auto [u,v]=edges[j==1?e:j==2?f:k];
                b[u]^=1u<<v; b[v]^=1u<<u;
            }
            int high=0;
            for(U x=0;x<(1u<<(n-1));++x) if(!((x>>i)&1)) {
                int q=d;
                for(int u=1;u<n;++u) if(u!=i)
                    q-=2*__builtin_popcount((b[u]^x^(-((x>>u)&1u)))&
                                             ((1u<<u)-1)&~(1u<<i));
                high=std::max(high,std::abs(q));
            }
            assert(high==m-2*j+2*(j==0?0:j==1?first[e]:j==2?r2:r3));
        }
    }
    return out;
}

int main(int argc,char** argv) {
    if(argc!=4) {
        std::cerr<<"usage: shells next.txt lo hi\n";
        return 1;
    }
    std::ifstream in(argv[1]);
    int lo=std::atoi(argv[2]),hi=std::atoi(argv[3]);
    assert(in && 15<=lo && lo<=hi && hi<=22);
    std::vector<Task> tasks;
    Task a{};
    int seed,steps,size,initial,step,final;
    while(in>>a.n>>a.arm>>a.rep>>seed>>steps>>size>>initial>>a.record>>step>>final) {
        assert(a.n>=15 && a.n<=22 && a.rep>=1024 && a.rep<1536 && a.arm>=0 && a.arm<=1);
        for(int i=0;i<a.n;++i) {
            in>>a.a[i];
            assert(in && !(a.a[i]>>a.n) && !(a.a[i]>>i&1u));
            for(int j=0;j<i;++j) assert((a.a[i]>>j&1u)==(a.a[j]>>i&1u));
        }
        if(lo<=a.n && a.n<=hi) tasks.push_back(a);
    }
    assert(in.eof() && int(tasks.size())==1024*(hi-lo+1));
    #pragma omp parallel for schedule(dynamic,1) ordered
    for(int t=0;t<int(tasks.size());++t) {
        const auto& data=tasks[t];
        auto rows=states(data);
        std::ostringstream line;
        line<<data.n<<" "<<data.rep<<" "<<data.arm;
        for(int i=0;i<data.n;++i) {
            auto s=sums(data,i,rows[i],data.rep==1024 && data.arm==0);
            for(auto x:s) line<<" "<<x;
        }
        #pragma omp ordered
        std::cout<<line.str()<<std::endl;
    }
    return 0;
}
