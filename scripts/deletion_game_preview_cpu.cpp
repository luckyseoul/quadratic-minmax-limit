// Use the same certified evaluator as the original large games.
// Build preview_evaluator.hpp by keeping the part of deletion_game_large.cpp
// before its main function. See the accompanying command manifest.
#include "preview_evaluator.hpp"
#include <cstdlib>

namespace {
template<int N>
Board step(Board a, int u, int v, std::mt19937_64& rng) {
    assert(0<=2*u && 2*u<=v);
    std::uniform_int_distribution<int> random(0,v-1);
    for(int i=0;i<N;++i) for(int j=i+1;j<N;++j)
        if(random(rng)<u) flip(a,i,j);
    return a;
}

// Replicate areas do not overlap with the earlier large run.
// The first fresh continuation in each cell also has a triangular scan.
template<int N>
void collect(const Board& source, int rate, int div, int samples, int draws,
             const std::string& dir) {
    using Row=std::array<std::uint8_t,N+2>;
    assert(rate==1 || rate==4);
    assert(div==N || div==2);
    assert(samples<=100000 && samples>0 && draws>0);
    const int v=64*div;
    const int u=rate*(div-1), w=v-2*rate;
    assert(rate*w+u*(v-2*rate)==v*w*rate/64);
    const std::uint64_t seed=18000000000ULL+N*100000000ULL+rate*10000000ULL+div*100000ULL;
    std::vector<Row> result(samples*draws);
    std::vector<Board> prefixes(samples);
    for(int t=0;t<samples;++t) {
        std::mt19937_64 rng(seed+t);
        prefixes[t]=step<N>(source,rate,v,rng);
    }
    #pragma omp parallel for schedule(dynamic,1)
    for(int id=0;id<samples*draws;++id) {
        // Draws share only the exposed board. Different rows have
        // disjoint PRNG seeds across all prefixes, cells and orders.
        std::mt19937_64 rng(seed*1000000ULL+id);
        Board a=step<N>(prefixes[id/draws],u,w,rng);
        auto r=play<N>(a);
        if(!id) validate<N>(a,r);
        assert(r.high<=N*(N-1)/2);
        result[id][0]=r.high & 255;
        result[id][1]=r.high >> 8;
        for(int i=0;i<N;++i) {
            assert(r.high>=r.sub[i] && r.high-r.sub[i]<N);
            result[id][i+2]=r.high-r.sub[i];
        }
    }
    const auto name=dir+"/n"+std::to_string(N)+"-r"+std::to_string(rate)
        +"-d"+std::to_string(div);
    std::ofstream out(name+".bin",std::ios::binary);
    assert(out && sizeof(Row)==N+2);
    for(int i=0;i<samples;++i) {
        for(int j=0;j<N;++j) {
            const U x=prefixes[i][j];
            for(int k=0;k<4;++k) out.put(char((x>>(k*8))&255u));
        }
        out.write(reinterpret_cast<const char*>(&result[i*draws]),draws*(N+2));
    }
    out.close();
    assert(out);
    std::cout<<name<<" "<<samples<<" "<<draws<<" "<<omp_get_wtime()<<std::endl;
}

template<int N>
void run(const Board& board, const std::string& dir) {
    // Give every prefix an even number of independent continuations.
    constexpr int draws=N<=23?64:(N<=26?32:(N<=28?16:8));
    constexpr int samples=N<=22?4096:(N<=24?2048:
        (N==25?1024:(N<=29?512:256)));
    for(int rate : {1,4}) for(int div : {N,2})
        collect<N>(board,rate,div,samples,draws,dir);
}
} // namespace

int main(int argc,char** argv) {
    if(argc!=5) {
        std::cerr<<"usage: CPU bank.txt first last output_directory\n";
        return 1;
    }
    int low=std::atoi(argv[2]), high=std::atoi(argv[3]);
    assert(19<=low && low<=high && high<=32);
    std::ifstream bank(argv[1]);
    assert(bank);
    int n, score, completed=0;
    while(bank>>n>>score) {
        Board board{};
        assert(n>=15 && n<=32);
        for(int i=0;i<n;++i) {
            bank>>board[i];
            assert(bank && (n==32 || !(board[i]>>n)) && !(board[i]>>i&1u));
            for(int j=0;j<i;++j) assert((board[i]>>j&1u)==(board[j]>>i&1u));
        }
        if(n<low || n>high) continue;
        switch(n) {
#define RUN(M) case M: run<M>(board,argv[4]); break;
            RUN(19) RUN(20) RUN(21) RUN(22) RUN(23) RUN(24) RUN(25)
            RUN(26) RUN(27) RUN(28) RUN(29) RUN(30) RUN(31) RUN(32)
#undef RUN
        }
        ++completed;
    }
    assert(completed==high-low+1);
    return 0;
}
