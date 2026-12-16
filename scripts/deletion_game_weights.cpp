// Exact paired games with small random perturbations to vertex weights.
// Sweep a single vertex's amplitude through every linear piece of the
// envelope. Signed 64-bit scores and exact rational breakpoint decisions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <vector>
#include <omp.h>

using I=std::int64_t;
using Board=std::array<unsigned,26>;
using Row=std::array<I,26>;
constexpr int scale=65536;

struct Line { I a,b; }; // score a+b*t, in integer units, 0 <= t <= 1
struct Law {
    I f=0,g=0,h=0,loss=0,d=0;
    int winners=0;
};

inline I value(Line l) {return l.a+l.b;}

std::string play(const Board& board,int n,int i,const Row& w,int trial) {
    // Delete i, enumerate the projective survivors by Gray code. The
    // extension maximizing the absolute full value adds the absolute
    // incident field to the absolute surviving quadratic.
    int m=n-1;
    std::array<int,26> ids{};
    for(int j=0,k=0;j<n;++j) if(j!=i) ids[k++]=j;
    Row field{},cross{},spin{};
    Row matrix[26]{};
    I q=0,linear=0;
    for(int j=0;j<m;++j) {
        int u=ids[j];
        spin[j]=1;
        cross[j]=((board[i]>>u)&1u)?-w[i]*w[u]:w[i]*w[u];
        linear+=cross[j];
        for(int k=0;k<m;++k) if(j!=k) {
            int v=ids[k];
            matrix[j][k]=((board[u]>>v)&1u)?-w[u]*w[v]:w[u]*w[v];
            field[j]+=matrix[j][k];
            if(j<k) q+=matrix[j][k];
        }
    }
    std::vector<Line> points;
    Law r;
    I extend=0,maxb=0;
    for(int j=0;j<m;++j) maxb+=std::abs(cross[j]);
    for(unsigned t=0;t<(1u<<(m-1));++t) {
        if(t) {
            int j=__builtin_ctz(t);
            I delta=-2*spin[j];
            spin[j]=-spin[j];
            q+=delta*field[j];
            linear+=delta*cross[j];
            #pragma omp simd
            for(int k=0;k<m;++k) field[k]+=delta*matrix[j][k];
        }
        if(trial==0 && (t<16 || (t%65536)==0)) {
            I check=0,lin=0;
            for(int j=0;j<m;++j) {
                lin+=cross[j]*spin[j];
                for(int k=0;k<j;++k) check+=matrix[j][k]*spin[j]*spin[k];
            }
            assert(check==q && lin==linear);
        }
        Line l{std::abs(q),std::abs(linear)};
        if(l.a>r.g) {r.g=l.a;extend=l.b;}
        else if(l.a==r.g) extend=std::max(extend,l.b);
        if(value(l)>r.f) {r.f=value(l);r.h=l.b;r.winners=1;}
        else if(value(l)==r.f) {r.h=std::min(r.h,l.b);++r.winners;}
        // A line below the current best at t=0 and t=1 could still win
        // inside. It is safe to discard a line only if even its largest
        // value fails against a constant lower bound on the whole curve.
        if(value(l)>=r.g) points.push_back(l);
    }
    r.d=r.f-r.g;
    r.loss=r.d-extend;
    assert(0<=r.loss && r.loss<=r.d && r.d<=r.h && r.h<=maxb);
    assert((r.h==r.d)==(r.loss==0));
    std::sort(points.begin(),points.end(),[](Line a,Line b) {
        return a.b==b.b ? a.a>b.a : a.b<b.b;
    });
    // Upper hull. Slopes increase. Keep the left derivative at 1.
    std::vector<Line> hull;
    for(Line z:points) {
        if(value(z)<r.g || (!hull.empty()&&hull.back().b==z.b)) continue;
        while(hull.size()>1) {
            Line b=hull.back(),a=hull[hull.size()-2];
            if(__int128(a.a-b.a)*(z.b-b.b)<__int128(b.a-z.a)*(b.b-a.b)) break;
            hull.pop_back();
        }
        hull.push_back(z);
    }
    std::vector<Line> use;
    for(int j=0;j<int(hull.size());++j) {
        if(j+1<int(hull.size()) && hull[j].a<=hull[j+1].a) continue;
        if(j>0 && value(hull[j])<=value(hull[j-1])) break;
        use.push_back(hull[j]);
    }
    assert(!use.empty() && use.front().a==r.g && use.front().b==extend);
    assert(value(use.back())==r.f && use.back().b==r.h);
    I first=0,second=0;
    for(int j=1;j<int(use.size());++j) {
        auto left=use[j-1],right=use[j];
        I u=left.a-right.a,v=right.b-left.b;
        assert(0<u && u<v);
        first+=u;
        second+=v-u;
    }
    assert(first==r.h-r.d && second==r.loss);
    if(trial==0) for(int z=0;z<=16;++z) {
        auto best=[z](const auto& list){
            I val=0;
            for(auto l:list) val=std::max(val,16*l.a+z*l.b);
            return val;
        };
        assert(best(use)==best(points));
    }
    std::ostringstream result;
    result<<r.f<<" "<<r.d<<" "<<r.h<<" "<<r.loss<<" "<<r.winners<<" "<<use.size();
    for(int j=1;j<int(use.size());++j)
        result<<" "<<use[j-1].a-use[j].a<<" "<<use[j].b-use[j-1].b;
    return result.str();
}

int main(int argc,char** argv) {
    if(argc!=6) {
        std::cerr<<"usage: weights bank.txt lo hi factor out\n";
        return 1;
    }
    int lo=std::atoi(argv[2]),hi=std::atoi(argv[3]),factor=std::atoi(argv[4]);
    assert(lo>=15 && hi<=26 && hi>=lo && factor>0 && factor<=8);
    std::ifstream bank(argv[1]);
    int n,score;
    while(bank>>n>>score) {
        if(n>26) break;
        Board a{};
        for(int j=0;j<n;++j) {
            bank>>a[j];
            assert(bank && !(a[j]>>n) && !(a[j]>>j&1u));
            for(int u=0;u<j;++u) assert((a[j]>>u&1u)==(a[u]>>j&1u));
        }
        if(n<lo || n>hi) continue;
        const int trials=factor*(n<=20?16384:n<=22?8192:n<=24?4096:2048);
        std::vector<std::string> data(trials);
        std::ofstream output(std::string(argv[5])+"/w"+std::to_string(n)+".txt");
        assert(output);
        #pragma omp parallel for schedule(dynamic,4)
        for(int k=0;k<trials;++k) {
            std::mt19937_64 rng(900000000ULL+1000000*n+k);
            Board b=a;
            for(int j=0;j<n;++j) for(int u=0;u<j;++u) if((rng()&63)==0) {
                b[u]^=1u<<j;
                b[j]^=1u<<u;
            }
            int i=std::uniform_int_distribution<int>(0,n-1)(rng);
            Row w,offset;
            for(int j=0;j<n;++j) offset[j]=std::uniform_int_distribution<int>(-4096,4096)(rng);
            std::ostringstream row;
            row<<k<<" "<<i;
            for(int z:{0,1,4}) {
                for(int j=0;j<n;++j) w[j]=scale+z*offset[j];
                row<<" "<<play(b,n,i,w,k);
            }
            data[k]=row.str();
        }
        for(auto& row:data) output<<row<<"\n";
        output.close();
        assert(output);
        std::cout<<"completed "<<n<<" "<<trials<<" triples "<<omp_get_wtime()<<std::endl;
    }
    assert(bank);
}
