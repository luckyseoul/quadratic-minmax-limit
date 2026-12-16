// Coordinated repairs of a fixed deletion. All unordered edge pairs at
// once, using signed responses within six points of winning. Build with
// g++ -std=c++17 -O3 -march=native -Wall -Wextra -fopenmp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <vector>
#include <omp.h>

using U=std::uint32_t;
using W=std::uint64_t;
using Board=std::array<U,32>;
using Edge=std::pair<int,int>;
using Path=std::vector<int>;
using Short=std::int16_t;
using Totals=std::vector<std::int64_t>;

inline int pop(U v) {return __builtin_popcount(v);}
void flip(Board& a,Edge e) {
    auto [i,j]=e;
    a[i]^=1u<<j; a[j]^=1u<<i;
}
Board erase(const Board& a,int n,int i) {
    Board b{};
    for(int j=0,k=0;j<n;++j) if(j!=i)
        b[k++]=(a[j]&((1u<<i)-1)) | ((U(W(a[j])>>(i+1)))<<i);
    return b;
}
Board noise(const Board& a,int n,int rate,std::uint64_t seed) {
    Board b=a;
    std::mt19937_64 gen(seed);
    for(int i=0;i<n;++i) for(int j=0;j<i;++j)
        if(int(gen()&63)<rate) flip(b,{i,j});
    return b;
}
int naive(const Board& a,int n) {
    int high=0;
    for(U x=0;x<(1u<<(n-1));++x) {
        int q=n*(n-1)/2;
        for(int i=1;i<n;++i) q-=2*pop((a[i]^x^(-((x>>i)&1u)))&((1u<<i)-1));
        high=std::max(high,std::abs(q));
    }
    return high;
}

struct Near {
    int best=0;
    std::array<std::vector<std::pair<U,int>>,4> groups;
    void add(U x,int q) {
        int m=std::abs(q);
        if(m>best) {
            int by=(m-best)/2;
            if(best) assert((m-best)%2==0);
            for(int j=3;j>=0;--j) {
                if(j>=by && best) groups[j].swap(groups[j-by]);
                else groups[j].clear();
            }
            best=m;
        }
        if(m>=best-6) groups[(best-m)/2].emplace_back(x,q);
    }
};

// Projective enumeration. A rising maximum retires whole deficit levels.
// Without a Near pointer only the scalar score is needed.
template<int N>
int play(const Board& a,Near* winners=nullptr) {
    constexpr int R=std::min(11,N/2), L=N-R, V=1<<(R-1);
    constexpr U mask=(U(1)<<L)-1;
    alignas(64) Short right[V], row[L][V], cross[V], scores[V];
    for(int w=0;w<V;++w) {
        int v=R*(R-1)/2;
        for(int i=0;i<R;++i)
            v-=pop(((a[L+i]>>L)^w^(-U((w>>i)&1)))&((U(1)<<R)-1));
        right[w]=v;
        int r=0;
        for(int i=0;i<L;++i) {
            int f=R-2*pop((a[i]>>L)^w);
            row[i][w]=2*f;
            r+=f;
        }
        cross[w]=r;
    }
    int high=0;
    for(U t=0;t<=mask;++t) {
        const U z=t^(t>>1);
        int base=L*(L-1)/2;
        for(int i=0;i<L;++i) base-=pop((a[i]^z^(-((z>>i)&1u)))&mask);
        Short biggest=0;
        int bit=t?__builtin_ctz(t):0;
        Short mul=t?(((z>>bit)&1u)?-1:1):0;
        #pragma omp simd reduction(max:biggest)
        for(int w=0;w<V;++w) {
            cross[w]+=mul*row[bit][w];
            scores[w]=cross[w]+right[w]+base;
            biggest=std::max(biggest,Short(std::abs(scores[w])));
        }
        high=std::max(high,int(biggest));
        if(winners && biggest>=high-6)
            for(int w=0;w<V;++w) if(std::abs(scores[w])>=high-6)
                winners->add(z|(U(w)<<L),scores[w]);
    }
    assert(!winners || (winners->best==high && !winners->groups[0].empty()));
    return high;
}

template<int N>
void all(const Board& a,const std::vector<Edge>& edges,Totals& sum,bool check) {
    constexpr int d=N*(N-1)/2;
    Near r;
    const int m=play<N>(a,&r);
    assert(m>8);
    std::array<int,d> single{};
    int size=0;
    for(auto& group:r.groups) size+=int(group.size());
    int words=(size+63)/64;
    std::vector<W> opposed(words*d);
    std::vector<int> gap;
    int used[5]={};
    for(int h=0;h<4;++h) for(auto [x,q]:r.groups[h]) {
        assert(m-std::abs(q)==2*h);
        int j=int(gap.size());
        gap.push_back(h);
        for(int k=h+1;k<=4;++k) used[k]=j/64+1;
        for(int e=0;e<d;++e) {
            auto [u,v]=edges[e];
            if(((a[u]>>v)^(x>>u)^(x>>v)^U(q<0))&1u) {
                opposed[e*words+j/64]|=W(1)<<(j%64);
                single[e]=std::max(single[e],2-h);
            }
        }
    }
    sum[0]+=m;
    if(check) assert(naive(a,N)==m);
    int idx=1+d;
    for(int e=0;e<d;++e) {
        const W* p=opposed.data()+e*words;
        sum[1+e]+=m-2+2*single[e];
        for(int f=e+1;f<d;++f) {
            const W* b=opposed.data()+f*words;
            int best=std::max(single[e],single[f]);
            const int end=used[4-best];
            for(int j=0;j<end;++j) if(W common=p[j]&b[j]) {
                best=std::max(best,4-gap[64*j+__builtin_ctzll(common)]);
                break;
            }
            int value=m-4+2*best;
            sum[idx++]+=value;
            if(check && (N<=9 || (N<=22 && e==d/3 && f==d-3))) {
                Board test=a;
                flip(test,edges[e]);
                flip(test,edges[f]);
                assert(naive(test,N)==value);
            }
        }
    }
    assert(idx==int(sum.size()));
}

void put(std::ostream& out,const Path& path) {
    out<<path.size();
    for(int e:path) out<<" "<<e;
}
Board change(Board a,const Path& path,const std::vector<Edge>& edges) {
    for(int e:path) flip(a,edges[e]);
    return a;
}

template<int N>
void series(const Board& base,int rate,int label,int batch,int trials,const std::string& folder) {
    constexpr int M=N-1,d=M*(M-1)/2,count=1+d+d*(d-1)/2;
    std::vector<Edge> edges,actions{{-1,-1}};
    for(int i=0;i<M;++i) for(int j=i+1;j<M;++j) edges.push_back({i,j});
    for(int i=0;i<d;++i) actions.push_back({i,-1});
    for(int i=0;i<d;++i) for(int j=i+1;j<d;++j) actions.push_back({i,j});
    assert(int(actions.size())==count);
    std::string prefix=folder+"/n"+std::to_string(N);
    std::ofstream train(prefix+".train"), test(prefix+".test");
    assert(train && test);
    std::uint64_t seed=4000000000ULL+N*10000000ULL;
    Board sub=erase(base,N,label);
    const int threads=omp_get_max_threads();
    std::vector<Path> choices(1);
    Path current;
    train<<N<<" "<<rate<<" "<<label<<" "<<batch<<" "<<trials<<" "<<count<<"\n";
    // Four forced pairs along a single path. Each round uses new masks.
    // Keep the best single at the root as a separate training control.
    for(int step=0;step<4;++step) {
        Board root=change(sub,current,edges);
        std::vector<Totals> partial(threads,Totals(count));
        #pragma omp parallel for schedule(dynamic,4)
        for(int t=0;t<batch;++t) {
            auto changed=noise(root,M,rate,seed+step*1000000ULL+t);
            all<M>(changed,edges,partial[omp_get_thread_num()],step==0 && t==0);
        }
        auto& sum=partial[0];
        for(int k=1;k<threads;++k) for(int j=0;j<count;++j) sum[j]+=partial[k][j];
        std::array<bool,d> seen{};
        for(int e:current) seen[e]=true;
        int picked=-1;
        for(int j=1+d;j<count;++j) {
            auto [e,f]=actions[j];
            if(!seen[e] && !seen[f] && (picked<0 || sum[j]<sum[picked])) picked=j;
        }
        assert(picked>=0);
        auto [e,f]=actions[picked];
        if(!step) {
            int e0=int(std::min_element(sum.begin()+1,sum.begin()+1+d)-sum.begin())-1;
            choices.push_back({e0});
        }
        train<<picked;
        for(auto v:sum) train<<" "<<v;
        train<<"\n";
        current.push_back(e); current.push_back(f);
        choices.push_back(current);
    }
    assert(choices.size()==6);
    // Choose among no edit and the five fixed alternatives from a
    // disjoint validation sample. Retain the individual test responses.
    int valid=std::max(2*batch,256);
    std::vector<std::array<int,7>> result(valid+trials);
    #pragma omp parallel for schedule(dynamic,4)
    for(int t=0;t<valid+trials;++t) {
        auto a=noise(base,N,rate,seed+5000000ULL+t);
        Board b=erase(a,N,label);
        auto& row=result[t];
        row[0]=t<valid?0:play<N>(a);
        for(int j=0;j<6;++j) row[j+1]=play<M>(change(b,choices[j],edges));
    }
    Totals costs(6);
    for(int t=0;t<valid;++t) for(int j=0;j<6;++j) costs[j]+=result[t][j+1];
    int sel=int(std::min_element(costs.begin(),costs.end())-costs.begin());
    train<<valid<<" "<<sel<<"\n";
    for(int j=0;j<6;++j) {
        train<<costs[j]<<" ";
        put(train,choices[j]); train<<"\n";
    }
    for(int t=valid;t<valid+trials;++t) {
        for(int j=0;j<7;++j) test<<(j?" ":"")<<result[t][j];
        test<<"\n";
    }
    train.close(); test.close(); assert(train && test);
    std::cout<<N<<" selected "<<sel<<" moves "<<choices[sel].size()
             <<" train "<<batch<<" test "<<trials<<" time "<<omp_get_wtime()<<std::endl;
}

int main(int argc,char** argv) {
    if(argc!=5) {
        std::cerr<<"usage: pairs schedule.txt lo hi output_dir\n"; return 1;
    }
    std::ifstream in(argv[1]);
    int lo=std::atoi(argv[2]),hi=std::atoi(argv[3]);
    int n,rate,label,batch,trials;
    while(in>>n>>rate>>label>>batch>>trials) {
        assert((n==10 || (n>=15 && n<=32)) && 0<=label && label<n && 0<rate && rate<=32);
        assert(0<batch && batch<1000000 && trials>1 && trials+2*batch+256<5000000);
        Board base{};
        for(int j=0;j<n;++j) {
            in>>base[j];
            assert(in && (n==32 || !(base[j]>>n)) && !((base[j]>>j)&1u));
            for(int u=0;u<j;++u) assert((base[j]>>u&1u)==(base[u]>>j&1u));
        }
        if(lo<=n && n<=hi) switch(n) {
#define SIZE(K) case K: series<K>(base,rate,label,batch,trials,argv[4]); break;
            SIZE(10) SIZE(15) SIZE(16) SIZE(17) SIZE(18) SIZE(19) SIZE(20)
            SIZE(21) SIZE(22) SIZE(23) SIZE(24) SIZE(25) SIZE(26) SIZE(27)
            SIZE(28) SIZE(29) SIZE(30) SIZE(31) SIZE(32)
#undef SIZE
        }
    }
    assert(in.eof());
    return 0;
}
