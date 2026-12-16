// Independent training games. Compile with -O3 -march=native -fopenmp -std=c++17.
// The objective is E Phi after common independent flips. Each visited
// template has exact spin responses on a fresh training batch.
// Outputs are candidates only. The input and validation games are separate.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>

using Mask = unsigned;
constexpr int MaxN=22;
constexpr int E=MaxN*(MaxN-1)/2;
using Board = std::array<Mask,MaxN>;
using Changes = std::array<int,E>;

void reverse_edge(Board& a, int i, int j) {
    a[i]^=1u<<j;
    a[j]^=1u<<i;
}

// Precompute the energy of each half and the signed sum on a crossing
// row for every half-spin. Assemble the full energy with a Gray walk.
template<int N>
int oracle(const Board& a, Changes* costs, bool check) {
    constexpr int l=N/2, r=N-l, u=1<<l, v=1<<(r-1);
    constexpr Mask mask=(1u<<N)-1;
    int left[u],right[v], fields[l][v];
    for(int z=0; z<u; ++z) {
        int score=l*(l-1)/2;
        for(int i=0;i<l;++i)
            score-=__builtin_popcount((a[i]^z^-(unsigned)((z>>i)&1)) & (u-1));
        left[z]=score;
    }
    for(int w=0;w<v;++w) {
        int score=r*(r-1)/2;
        for(int i=0;i<r;++i)
            score-=__builtin_popcount(((a[l+i]>>l)^w^-(unsigned)((w>>i)&1)) & ((1u<<r)-1));
        right[w]=score;
        for(int i=0;i<l;++i) fields[i][w]=r-2*__builtin_popcount((a[i]>>l)^w);
    }
    std::array<Board,2> opposed{};
    int high=-100000;
    int cross[v]={};
    for(int i=0;i<l;++i)
        for(int w=0;w<v;++w) cross[w]+=fields[i][w];
    for(int step=0;step<u;++step) {
        int z=step^(step>>1);
        if(step) {
            int i=__builtin_ctz(step);
            int f=(z>>i)&1?-2:2;
            for(int w=0;w<v;++w) cross[w]+=f*fields[i][w];
        }
        int row_high=0;
        for(int w=0;w<v;++w)
            row_high=std::max(row_high,std::abs(left[z]+right[w]+cross[w]));
        if(high<row_high) {
            if(high+2==row_high) opposed[1]=opposed[0];
            else opposed[1]={};
            opposed[0]={};
            high=row_high;
        }
        if(!costs || row_high<high-2) continue;
        for(int w=0;w<v;++w) {
            int q=left[z]+right[w]+cross[w];
            int gap=high-std::abs(q);
            if(gap>2) continue;
            Mask x=z | (w<<l);
            if(check) {
                int naive=0;
                for(int i=0;i<N;++i)
                    for(int j=0;j<i;++j)
                        naive+=1-2*int(((a[i]>>j)^(x>>i)^(x>>j))&1);
                assert(q==naive);
            }
            for(int i=0;i<N;++i)
                opposed[gap/2][i]|=(a[i]^x^-(Mask)(((x>>i)&1)^(q<0))) & mask;
        }
    }
    assert(high>2);
    if(costs) {
        int e=0;
        for(int i=0;i<N;++i) for(int j=i+1;j<N;++j) {
            int diff=(opposed[0][i]>>j)&1 ? 2 : ((opposed[1][i]>>j)&1 ? 0 : -2);
            if(check && (N<=14 || (i==0 && j<=3))) {
                Board test=a;
                reverse_edge(test,i,j);
                assert(oracle<N>(test,nullptr,false)==high+diff);
            }
            (*costs)[e++]+=diff;
        }
    }
    return high;
}

template<int N>
void game(int rate, int replica, int rounds, int batch, int seed) {
    std::mt19937_64 rng(seed);
    constexpr int d=N*(N-1)/2;
    Board a{},best{};
    std::array<std::pair<int,int>,d> edges;
    int idx=0;
    for(int i=0;i<N;++i) for(int j=i+1;j<N;++j) {
        edges[idx++]={i,j};
        if(rng()&1) reverse_edge(a,i,j);
    }
    Changes tabu{};
    int record=std::numeric_limits<int>::max(), initial=0, first_step=0;
    for(int t=0;t<rounds;++t) {
        Changes changes{};
        int total=0;
        for(int k=0;k<batch;++k) {
            Board b=a;
            if(rate)
                for(auto [i,j]: edges) if(int(rng()&63)<rate) reverse_edge(b,i,j);
            total+=oracle<N>(b,&changes,t==0 && k==0 && replica==0);
        }
        if(!t) initial=total;
        if(total<record) {
            record=total;
            best=a;
            first_step=t;
        }
        // A short tabu period and an occasional random move permit
        // leaving a plateau. The recorded score is training data only.
        int chosen=-1;
        int low=std::numeric_limits<int>::max();
        for(int e=0;e<d;++e) if(tabu[e]<=t) {
            int price=changes[e]*1024+int(rng()&1023);
            if(price<low) {low=price; chosen=e;}
        }
        if(t>0 && t%13==0) chosen=rng()%d;
        assert(chosen>=0);
        tabu[chosen]=t+6;
        auto [i,j]=edges[chosen];
        reverse_edge(a,i,j);
    }
    int clean=oracle<N>(best,nullptr,false);
    #pragma omp critical
    {
        std::cout<<N<<' '<<rate<<' '<<replica<<' '<<seed<<' '<<rounds<<' '<<batch
                 <<' '<<initial<<' '<<record<<' '<<first_step<<' '<<clean;
        for(int i=0;i<N;++i) std::cout<<' '<<best[i];
        std::cout<<std::endl;
    }
}

int main(int argc,char** argv) {
    if(argc!=7) {
        std::cerr<<"usage: train min_n max_n offset replicas rounds noisy_batch\n";
        return 1;
    }
    int lo=std::atoi(argv[1]),hi=std::atoi(argv[2]),off=std::atoi(argv[3]);
    int reps=std::atoi(argv[4]), rounds=std::atoi(argv[5]), batch=std::atoi(argv[6]);
    assert(11<=lo && lo<=hi && hi<=MaxN && reps>0 && off>=0 && off+reps<500);
    assert(rounds>0 && rounds<=4096 && batch>0 && batch<=8192);
    int rates[]={0,1,4,8};
    int count=reps*4*(hi-lo+1);
    std::cerr<<"threads "<<omp_get_max_threads()<<" games "<<count<<std::endl;
    #pragma omp parallel for schedule(dynamic,1)
    for(int id=0;id<count;++id) {
        int n=hi-id%(hi-lo+1);
        int j=id/(hi-lo+1);
        int rate=rates[j%4], rep=off+j/4;
        int seed=15000000+10000*n+1000*(j%4)+rep;
        int k=rate?batch:1;
        switch(n) {
#define ORDER(N) case N: game<N>(rate,rep,rounds,k,seed); break;
            ORDER(11) ORDER(12) ORDER(13) ORDER(14) ORDER(15) ORDER(16)
            ORDER(17) ORDER(18) ORDER(19) ORDER(20) ORDER(21) ORDER(22)
#undef ORDER
        }
    }
    return 0;
}
