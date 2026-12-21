// Enumerate all shortest paths' endpoints for the 13 nontrivial 15 -> 14
// deletions. Check the one-edge extension relation and geometry of supports.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>
#include <omp.h>
using namespace std;
using Bits=__uint128_t;
const Bits full=(Bits(1)<<91)-1;
int count_bits(Bits x){
    return __builtin_popcountll(x)+__builtin_popcountll(x>>64);
}
struct Test {int base; Bits helpful;};
struct Board {
    vector<Test> tests;
    array<unsigned,91> incident;
    set<Bits> hits;
    void visit(Bits chosen,Bits free_edges,int budget,int cap){
        int used=count_bits(chosen);
        for(auto [q,positive]:tests){
            if(q+2*used<=cap)break;
            int now=q+2*used-4*count_bits(chosen&positive);
            if(abs(now)<=cap)continue;
            int need=(abs(now)-cap)/2;
            if(need>budget)return;
            Bits possible=free_edges&(now>0?positive:~positive);
            // Every legal continuation contains a first helpful edge.
            // Exclude all earlier helpful edges but keep every other option.
            while(count_bits(possible)>=need){
                Bits e=possible&-possible;
                possible^=e;
                free_edges^=e;
                visit(chosen|e,free_edges,budget-1,cap);
            }
            return;
        }
        assert(budget==0); // any shorter hit contradicts the earlier minimum
        assert(hits.insert(chosen).second);
    }
    bool star(Bits s){
        unsigned v=(1<<14)-1;
        for(int e=0;e<91;e++)if((s>>e)&1)v&=incident[e];
        return v!=0;
    }
    void solve(int skip,const array<int,15>& a){
        for(int x=0;x<(1<<13);x++){
            int e=0;
            Bits plus=0;
            for(int i=0;i<14;i++)for(int j=i+1;j<14;j++,e++){
                incident[e]=(1<<i)|(1<<j);
                int b=(a[i+(i>=skip)]>>(j+(j>=skip)))&1;
                if(((x>>i&1)^(x>>j&1))==b)plus|=Bits(1)<<e;
            }
            int q=2*count_bits(plus)-91;
            if(abs(q)>9)tests.push_back({abs(q),q>0?plus:full^plus});
        }
        sort(tests.begin(),tests.end(),[](Test a,Test b){return a.base>b.base;});
        visit(0,full,5,23);
        auto five=hits;hits.clear();
        visit(0,full,6,21);
        assert(!hits.empty()&&!five.empty());
        set<Bits> prefixes;
        int stars5=0,stars6=0;
        for(Bits s:five)stars5+=star(s);
        for(Bits s:hits){
            stars6+=star(s);
            for(Bits r=s;r;r&=r-1){
                Bits p=s^(r&-r);
                assert(five.count(p));
                prefixes.insert(p);
            }
        }
        #pragma omp critical
        {
            cout<<skip<<","<<five.size()<<","<<hits.size()<<","<<prefixes.size()
                <<","<<stars5<<","<<stars6<<"\n";
        }
    }
};
int main(){
    int n,f;cin>>n>>f;
    assert(n==15&&f==27);
    array<int,15> a;
    for(int &r:a)cin>>r;
    assert(cin);
    #pragma omp parallel for schedule(dynamic)
    for(int i=1;i<=13;i++)Board{}.solve(i,a);
}
