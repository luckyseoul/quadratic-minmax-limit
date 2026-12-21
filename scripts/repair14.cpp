// Compare caps 21 and 23 on every 14-vertex restriction by branching on
// a violated spin. The input is the same as for repair_targets.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <omp.h>
using namespace std;
using Mask=__uint128_t;
struct Cut {Mask pos; int q;};
struct Instance {int n,m; array<int,16> rows;};
static int size128(Mask m){
    return __builtin_popcountll(m)+__builtin_popcountll(m>>64);
}
static int first(Mask m){
    return (uint64_t)m?__builtin_ctzll(m):64+__builtin_ctzll(m>>64);
}
const Mask all=(Mask(1)<<91)-1;
struct Search {
    vector<Cut> cuts;
    Mask answer=0;
    bool go(Mask edits,Mask avail,int used,int left,int goal){
        for(const auto& c:cuts){
            if(c.q+2*used<=goal)break;
            int value=c.q+2*used-4*size128(c.pos&edits);
            if(abs(value)<=goal)continue;
            int need=(abs(value)-goal+1)/2;
            if(need>left)return false;
            Mask choices=avail&(value>0?c.pos:~c.pos);
            // Every feasible extension flips at least 'need' helpful edges.
            // Split according to its first such edge.
            for(int count=size128(choices);count>=need;--count){
                Mask bit=choices&-choices;
                choices^=bit;avail^=bit;
                if(go(edits|bit,avail,used+1,left-1,goal))return true;
            }
            return false;
        }
        answer=edits;
        return true;
    }
    void solve(Instance I){
        int v[14],k=0;
        for(int i=0;i<I.n;i++)if(I.m>>i&1)v[k++]=i;
        assert(k==14);
        for(int x=0;x<8192;x++){
            Mask pos=0;int e=0;
            for(int i=0;i<14;i++)for(int j=i+1;j<14;j++,e++)
                if(!(((x>>i)^(x>>j)^(I.rows[v[i]]>>v[j]))&1))pos|=Mask(1)<<e;
            int q=2*size128(pos)-91;
            cuts.push_back(q<0?Cut{all^pos,-q}:Cut{pos,q});
        }
        sort(cuts.begin(),cuts.end(),[](Cut a,Cut b){return a.q>b.q;});
        for(int g:{21,23}){
            int d=0;
            while(d<=6&&!go(0,all,0,d,g))++d;
            #pragma omp critical
            {
                cout<<I.n<<","<<I.m<<","<<g<<","<<(d>6?-1:d)<<",";
                if(d<=6)while(answer){
                    int i=first(answer);answer&=answer-1;
                    cout<<i<<(answer?"-":"");
                }
                cout<<"\n";
            }
        }
    }
};
int main(){
    int n,f,z;
    vector<Instance> tasks;
    while(cin>>n>>f){
        assert(n==15||n==16);
        Instance I{};I.n=n;
        for(int i=0;i<n;i++)cin>>I.rows[i];
        for(int i=8;i<n;i++)cin>>z;
        assert(cin);
        for(I.m=0;I.m<(1<<n);I.m++)if(__builtin_popcount(I.m)==14)tasks.push_back(I);
    }
    assert(tasks.size()==135);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<135;i++)Search{}.solve(tasks[i]);
}
