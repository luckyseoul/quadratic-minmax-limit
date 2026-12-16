// Exact signed responses, all vertex deletions, and all one-edge edits
// of every deletion.  A common noise draw is used for *every* move.
// Build: g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

using U=std::uint32_t;
using Board=std::array<U,32>;
using Signed=std::int16_t;
constexpr int MaxK=32*(1+31*30/2);
inline int pop(U v) {return __builtin_popcount(v);}

struct Answer {
    int high=0, count=0;
    std::array<int,32> least{}, sub{}, best_old{};
    U first=0, varies=0;
    bool both=false;
    std::array<Board,32> bad[2]{};
    // signed values for level h and h-2. bad[0] records opponents
    // among maximizers, bad[1] among runners-up at distance two.
    void update(int n, const Board& a, U x, int q) {
        int m=std::abs(q);
        if(m==high) {
            if(count==0) {first=x; varies=0; both=false;}
            else {varies|=first^x;}
            ++count;
        }
        for(int i=0;i<n;++i) {
            U neg=a[i]^x^(-((x>>i)&1u));
            int h=n-1-2*pop(neg & (~U(0)>>(32-n)));
            if(m==high) {
                least[i]=std::min(least[i],q<0?-h:h);
            }
            int v=q-h, b=std::abs(v);
            // It suffices to visit the stronger of the two extensions.
            if(b>m || b<sub[i]-2) continue;
            if(b>sub[i]) {
                if(b==sub[i]+2) bad[1][i]=bad[0][i];
                else bad[1][i].fill(0);
                bad[0][i].fill(0);
                sub[i]=b;
                best_old[i]=0;
            }
            if(b==sub[i]) best_old[i]=std::max(best_old[i],m);
            auto& r=bad[(sub[i]-b)/2][i];
            for(int j=0;j<n;++j)
                r[j]|=a[j]^x^(-(((x>>j)&1u)^U(v<0)));
        }
    }
    int delta(int i,int j,int k) const {
        return (bad[0][i][j]>>k)&1 ? 2 : ((bad[1][i][j]>>k)&1 ? 0 : -2);
    }
};

// Evaluate all energies in two passes.  On pass one record a full
// witness, giving n lower bounds on the restricted maxima.  On pass
// two one common cutoff suffices for all restrictions and their edits.
template<int N>
Answer play(const Board& a) {
    constexpr int R=std::min(11,N/2), L=N-R, V=1<<(R-1);
    constexpr U part=(U(1)<<L)-1;
    alignas(64) Signed right[V], row[L][V], cross[V], scores[V];
    for(int w=0;w<V;++w) {
        int v=R*(R-1)/2;
        for(int i=0;i<R;++i)
            v-=pop(((a[L+i]>>L)^w^(-U((w>>i)&1)))&((U(1)<<R)-1));
        right[w]=v;
        int z=0;
        for(int i=0;i<L;++i) {
            int f=R-2*pop((a[i]>>L)^w);
            row[i][w]=2*f;
            z+=f;
        }
        cross[w]=z;
    }
    // The left part depends only on the board and the left spin.
    std::vector<Signed> left(U(1)<<L);
    for(U z=0;z<=part;++z) {
        int v=L*(L-1)/2;
        for(int i=0;i<L;++i)
            v-=pop((a[i]^z^(-((z>>i)&1u)))&part);
        left[z]=v;
    }
    Answer r;
    r.least.fill(N);
    int cutoff=0;
    int first_sign=0;
    U seed=0;
    for(int pass=0;pass<2;++pass) {
        // Reflected Gray walk. Final state is 1<<(L-1), so the first
        // update of the second pass restores state zero.
        for(U t=0;t<=part;++t) {
            const U z=t^(t>>1);
            int b=left[z];
            Signed high=0;
            if(t||pass) {
                int i=t?__builtin_ctz(t):L-1;
                Signed f=((z>>i)&1u)?-1:1;
                #pragma omp simd reduction(max:high)
                for(int w=0;w<V;++w) {
                    cross[w]+=f*row[i][w];
                    Signed q=cross[w]+right[w]+b;
                    scores[w]=q;
                    high=std::max(high,Signed(std::abs(q)));
                }
            } else {
                for(int w=0;w<V;++w) {
                    scores[w]=cross[w]+right[w]+b;
                    high=std::max(high,Signed(std::abs(scores[w])));
                }
            }
            if(!pass) {
                if(high>r.high) {
                    r.high=high;
                    int w=0;
                    while(std::abs(scores[w])!=high) ++w;
                    seed=z|(U(w)<<L);
                }
                continue;
            }
            if(high<cutoff) continue;
            for(int w=0;w<V;++w) if(std::abs(scores[w])>=cutoff) {
                U x=z|(U(w)<<L);
                int q=scores[w];
                if(std::abs(q)==r.high) {
                    if(!first_sign) first_sign=q;
                    if(first_sign!=q) r.both=true;
                }
                r.update(N,a,x,q);
            }
        }
        if(!pass) {
            int sum=0, biggest=0;
            int field[N];
            for(int i=0;i<N;++i) {
                int h=N-1-2*pop((a[i]^seed^(-((seed>>i)&1u))) & (~U(0)>>(32-N)));
                sum+=h;
                field[i]=h;
                biggest=std::max(biggest,std::abs(h));
            }
            assert(std::abs(sum)==2*r.high);
            for(int i=0;i<N;++i)
                r.sub[i]=std::abs(sum/2-field[i]);
            cutoff=r.high-biggest-2;
        }
    }
    assert(r.count>0);
    for(int i=0;i<N;++i) {
        int saved=r.high-r.sub[i], deficit=r.high-r.best_old[i];
        assert(0<=deficit && deficit<=saved && saved<=r.least[i]);
        assert((deficit==0)==(saved==r.least[i]));
    }
    return r;
}

void flip(Board& a,int i,int j) {a[i]^=1u<<j; a[j]^=1u<<i;}

template<int N>
void validate(const Board& a, const Answer& r) {
    // Independent triangular scan for the whole board, restrictions,
    // and a fixed sample of edited restrictions on the first noise draw.
    int highest=0, winners=0;
    std::array<int,N> mx{},mx_a{},mx_b{},floor{};
    floor.fill(N);
    const U states=1u<<(N-1);
    for(U x=0;x<states;++x) {
        int q=N*(N-1)/2;
        for(int i=1;i<N;++i)
            q-=2*pop((a[i]^x^(-((x>>i)&1u)))&((U(1)<<i)-1));
        if(std::abs(q)>highest) {highest=std::abs(q);winners=0;floor.fill(N);}
        if(std::abs(q)==highest) ++winners;
        if(std::abs(q)<r.high-(N-1)-4) continue;
        for(int i=0;i<N;++i) {
            int h=N-1-2*pop((a[i]^x^(-((x>>i)&1u)))&(~U(0)>>(32-N)));
            if(std::abs(q)==highest) floor[i]=std::min(floor[i],q<0?-h:h);
            int y=q-h;
            mx[i]=std::max(mx[i],std::abs(y));
            int j=(i+1)%N,k=(i+2)%N,l=(i+3)%N;
            int p=1-2*int(((a[j]>>k)^(x>>j)^(x>>k))&1u);
            int s=1-2*int(((a[k]>>l)^(x>>k)^(x>>l))&1u);
            mx_a[i]=std::max(mx_a[i],std::abs(y-2*p));
            mx_b[i]=std::max(mx_b[i],std::abs(y-2*s));
        }
    }
    assert(highest==r.high && winners==r.count);
    for(int i=0;i<N;++i) {
        int j=(i+1)%N,k=(i+2)%N,l=(i+3)%N;
        assert(r.sub[i]==mx[i] && floor[i]==r.least[i]);
        assert(mx_a[i]==mx[i]+r.delta(i,j,k) && mx_b[i]==mx[i]+r.delta(i,k,l));
    }
}

template<int N>
void series(const Board& base,int clean,int rate,int trials,const std::string& out) {
    constexpr int K=1+(N-1)*(N-2)/2;
    int train=trials/4;
    auto path=out+"/n"+std::to_string(N)+"-r"+std::to_string(rate);
    std::ofstream moves(path+".train"), hold(path+".test");
    assert(moves && hold);
    std::array<std::int64_t,MaxK> sum{};
    std::vector<Answer> data(trials+1);
    #pragma omp parallel for schedule(dynamic,1)
    for(int t=0;t<=trials;++t) {
        Board a=base;
        if(t) {
            std::mt19937_64 rng(301000000ULL+N*10000000ULL+rate*1000000ULL+t);
            for(int j=0;j<N;++j) for(int k=j+1;k<N;++k)
                if(int(rng()&63)<rate) flip(a,j,k);
        }
        data[t]=play<N>(a);
        if(!t) assert(data[t].high==clean);
        if(t==1) validate<N>(a,data[t]);
    }
    for(int t=0;t<=train;++t) {
        const auto& r=data[t];
        for(int i=0;i<N;++i) {
            int idx=i*K;
            auto add=[&](int v) {
                if(t) sum[idx]+=v;
                else moves<<v<<" ";
                ++idx;
            };
            add(r.sub[i]);
            for(int j=0;j<N;++j) if(i!=j) for(int k=j+1;k<N;++k)
                if(k!=i) add(r.sub[i]+r.delta(i,j,k));
            assert(idx==(i+1)*K);
        }
    }
    moves<<"\n";
    for(int j=0;j<N*K;++j) moves<<sum[j]<<" ";
    moves<<"\n";
    int del=0;
    for(int i=1;i<N;++i) if(sum[i*K]<sum[del*K]) del=i;
    int seq=int(std::min_element(sum.begin()+del*K,sum.begin()+(del+1)*K)-sum.begin());
    int joint=int(std::min_element(sum.begin(),sum.begin()+N*K)-sum.begin());
    moves<<train<<" "<<trials-train<<" "<<del<<" "<<seq<<" "<<joint<<"\n";
    for(int t=train+1;t<=trials;++t) {
        const auto& r=data[t];
        hold<<r.high<<" "<<r.count<<" "<<pop(r.varies)<<" "<<r.both;
        for(int i=0;i<N;++i) hold<<" "<<r.high-r.sub[i];
        for(int i=0;i<N;++i) hold<<" "<<r.least[i];
        for(int i=0;i<N;++i) hold<<" "<<r.high-r.best_old[i];
        for(int id:{seq,joint}) {
            int i=id/K, edge=id%K, edit=0;
            for(int j=0;j<N;++j) if(i!=j) for(int k=j+1;k<N;++k)
                if(k!=i && --edge==0) edit=r.delta(i,j,k);
            hold<<" "<<r.high-r.sub[i]-edit;
        }
        hold<<"\n";
    }
    moves.close(); hold.close(); assert(moves && hold);
    std::cout<<"n "<<N<<" rate "<<rate<<" trials "<<trials<<" del "<<del
             <<" seq "<<seq<<" joint "<<joint<<" time "<<omp_get_wtime()<<std::endl;
}

int main(int argc,char** argv) {
    if(argc!=6) {
        std::cerr<<"usage: large bank.txt first last trials_factor out\n";
        return 1;
    }
    int lo=std::atoi(argv[2]),hi=std::atoi(argv[3]),factor=std::atoi(argv[4]);
    assert(15<=lo && lo<=hi && hi<=32 && factor>=1 && factor<=8);
    std::ifstream bank(argv[1]);
    assert(bank);
    int n,score;
    while(bank>>n>>score) {
        Board a{};
        assert(15<=n && n<=32);
        for(int i=0;i<n;++i) {
            bank>>a[i];
            assert(bank && (n==32 || !(a[i]>>n)) && !(a[i]>>i&1u));
            for(int j=0;j<i;++j) assert((a[i]>>j&1u)==(a[j]>>i&1u));
        }
        if(n<lo || n>hi) continue;
        for(int rate : {1,4}) {
            int trials=(n<=23?32768:(n<=26?16384:(n<=29?8192:4096)))*factor;
            switch(n) {
#define ONE(M) case M: series<M>(a,score,rate,trials,argv[5]); break;
                ONE(15) ONE(16) ONE(17) ONE(18) ONE(19) ONE(20) ONE(21)
                ONE(22) ONE(23) ONE(24) ONE(25) ONE(26) ONE(27)
                ONE(28) ONE(29) ONE(30) ONE(31) ONE(32)
#undef ONE
            }
        }
    }
    return 0;
}
