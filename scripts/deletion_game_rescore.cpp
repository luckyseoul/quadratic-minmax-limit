// Independent integer check on each reported matched search record.
// Input from stdin, one line per search. No split or Gray enumeration.
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <iostream>
#include <vector>
#include <omp.h>

struct Row {
    int n, score;
    std::array<unsigned,22> neg{};
};

int main() {
    std::vector<Row> records;
    int n, rate, rep, seed, steps, size, initial, record, first, last;
    std::ios_base::sync_with_stdio(false);
    while (std::cin >> n >> rate >> rep >> seed >> steps >> size
                    >> initial >> record >> first >> last) {
        assert(15 <= n && n <= 22 && seed == 21000000+10000*n+rep);
        assert(0 <= rep && rep < 4096 && (rate==0 || rate==1 || rate==4 || rate==8));
        assert(size==(rate ? 16 : 1) && steps*size==3072 && 0<=first && first<steps);
        assert(record <= initial && record <= last);
        Row data{n,record,{}};
        for(int i=0;i<n;++i) {
            std::cin >> data.neg[i];
            assert(std::cin && (data.neg[i]>>n)==0 && ((data.neg[i]>>i)&1)==0);
            for(int j=0;j<i;++j)
                assert(((data.neg[i]>>j)&1)==((data.neg[j]>>i)&1));
        }
        records.push_back(data);
    }
    assert(std::cin.eof() && records.size() == 8*4*4096);
    std::uint64_t total=0;
    #pragma omp parallel for schedule(dynamic,4) reduction(+:total)
    for (int idx=0; idx<int(records.size()); ++idx) {
        const auto& a=records[idx];
        int m=a.n, high=0;
        const unsigned states=1u<<(m-1);
        for (unsigned x=0;x<states;++x) {
            int v=m*(m-1)/2;
            for(int i=1;i<m;++i) {
                unsigned f=((x>>i)&1)?~x:x;
                v-=2*__builtin_popcount((a.neg[i]^f)&((1u<<i)-1));
            }
            high=std::max(high,std::abs(v));
        }
        assert(high==a.score);
        total+=states;
    }
    std::cout << "checked " << records.size() << " exact scores over " << total
              << " spin pairs" << std::endl;
    return 0;
}
