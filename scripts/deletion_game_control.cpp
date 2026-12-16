// Equal-work control on fresh initial boards, distinct from screening.
// Compile as a separate translation unit with the same flags as train.
// Entry point here supersedes the original command line.
#define main original_training_main
#include "deletion_game_train.cpp"
#undef main

template<int N>
void matched(int task, int rep, int steps, int batch) {
    // Four policies from the same start. Give all three noisy policies
    // common noise masks at nested rates. Use a separate move generator.
    constexpr int d=N*(N-1)/2;
    int rate=task==0 ? 0 : (task==1 ? 1 : (task==2 ? 4 : 8));
    const int seed=21000000+N*10000+rep;
    std::mt19937_64 rng(seed),noise(100000000+seed);
    Board a{},best{};
    std::array<std::pair<int,int>,d> edges;
    int idx=0;
    for(int i=0;i<N;++i) for(int j=i+1;j<N;++j) {
        edges[idx++]={i,j};
        if(rng()&1) reverse_edge(a,i,j);
    }
    Changes tabu{};
    int record=10000, initial=0, first_step=0, final_score=0;
    int rounds=rate ? steps : steps*batch;
    for(int t=0;t<rounds;++t) {
        Changes changes{};
        int clean=oracle<N>(a,rate?nullptr:&changes,t==0 && rep==0);
        if(!t) initial=clean;
        if(clean<record) {record=clean;best=a;first_step=t;}
        final_score=clean;
        if(rate) for(int k=1;k<batch;++k) {
            Board b=a;
            for(auto [i,j]: edges) if(int(noise()&63)<rate) reverse_edge(b,i,j);
            oracle<N>(b,&changes,t==0 && k==1 && rep==0);
        }
        int chosen=-1,low=std::numeric_limits<int>::max();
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
    #pragma omp critical
    {
        std::cout<<N<<' '<<rate<<' '<<rep<<' '<<seed<<' '<<rounds<<' '
                 <<(rate?batch:1)<<' '<<initial<<' '<<record<<' '<<first_step
                 <<' '<<final_score;
        for(int i=0;i<N;++i) std::cout<<' '<<best[i];
        std::cout<<std::endl;
    }
}

int main(int argc,char** argv) {
    if(argc!=7) {
        std::cerr<<"usage: control min_n max_n offset pairs rounds batch\n";
        return 1;
    }
    int lo=std::atoi(argv[1]),hi=std::atoi(argv[2]),start=std::atoi(argv[3]);
    int reps=std::atoi(argv[4]),rounds=std::atoi(argv[5]),batch=std::atoi(argv[6]);
    assert(15<=lo && lo<=hi && hi<=22 && start>=0 && start+reps<=10000);
    assert(1<=rounds && rounds<=2048 && 2<=batch && batch<=1024 && reps>=1);
    std::cerr<<"threads "<<omp_get_max_threads()<<" matched starts "<<(hi-lo+1)*reps
             <<" score batches per treatment per start "<<rounds*batch<<std::endl;
    #pragma omp parallel for schedule(dynamic,1)
    for(int id=0;id<4*reps*(hi-lo+1);++id) {
        int n=hi-(id/4)%(hi-lo+1);
        int task=id%4,rep=start+id/(4*(hi-lo+1));
        switch(n) {
#define PAIR(N) case N: matched<N>(task,rep,rounds,batch); break;
            PAIR(15) PAIR(16) PAIR(17) PAIR(18) PAIR(19) PAIR(20) PAIR(21) PAIR(22)
#undef PAIR
        }
    }
}
