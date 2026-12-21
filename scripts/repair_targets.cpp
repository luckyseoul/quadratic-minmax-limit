// All retained sets and all edit sets up to radius three, stopping at the
// first hit for each target. Each spin and its negation have the same score.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <cstdint>
#include <omp.h>
using namespace std;
using i64 = int64_t;
struct Job {int n,k,mask,score,goal[3],a[16];};
struct Result {array<int,3> dist{-1,-1,-1}; int edges[3][3]={};};
struct Spin {int x,q;};
Result solve(const Job& J){
    const int k=J.k;
    int v[16],cnt=0;
    for(int j=0;j<J.n;j++) if(J.mask>>j&1) v[cnt++]=j;
    assert(cnt==k);
    int bit[120],sgn[120],e=0;
    for(int i=0;i<k;i++)for(int j=i+1;j<k;j++){
        bit[e]=(1<<i)|(1<<j);
        sgn[e++]=(J.a[v[i]]>>v[j]&1)?-1:1;
    }
    auto term=[&](int x,int b){return __builtin_parity(x&bit[b])?-sgn[b]:sgn[b];};
    int best=min({J.goal[0],J.goal[1],J.goal[2]});
    vector<Spin> trials;
    for(int x=0;x<(1<<(k-1));x++){
        int q=0;
        for(int j=0;j<e;j++)q+=term(x,j);
        if(abs(q)+6>best) trials.push_back({x,q});
    }
    sort(trials.begin(),trials.end(),[](Spin a,Spin b){return abs(a.q)>abs(b.q);});
    Result out;
    int left=3;
    for(int d=0;d<=3&&left;d++){
        int g=-1;
        for(int i=0;i<3;i++)if(out.dist[i]<0)g=max(g,J.goal[i]);
        if(!trials.empty()&&abs(trials[0].q)>g+2*d)continue;
        for(int u=0;u<(d?e:1)&&left;u++)
        for(int w=d>=2?u+1:0;w<(d>=2?e:1)&&left;w++)
        for(int y=d>=3?w+1:0;y<(d>=3?e:1)&&left;y++){
            int m=0;
            for(auto [x,q]:trials){
                if(abs(q)+2*d<=best)break;
                if(d>=1)q-=2*term(x,u);
                if(d>=2)q-=2*term(x,w);
                if(d>=3)q-=2*term(x,y);
                m=max(m,abs(q));
                if(m>g)break;
            }
            if(m>g)continue;
            for(int i=0;i<3;i++)if(out.dist[i]<0&&m<=J.goal[i]){
                out.dist[i]=d; left--;
                out.edges[i][0]=u;out.edges[i][1]=w;out.edges[i][2]=y;
            }
            g=-1;
            for(int i=0;i<3;i++)if(out.dist[i]<0)g=max(g,J.goal[i]);
        }
    }
    return out;
}
int main(){
    vector<Job> jobs;
    int n,f;
    while(cin>>n>>f){
        assert(n==15||n==16);
        Job a{};a.n=n;a.score=f;
        for(int i=0;i<n;i++)cin>>a.a[i];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            assert((a.a[i]>>j&1)==(a.a[j]>>i&1));
            if(i==j)assert(!(a.a[i]>>i&1));
        }
        int mins[16]={};
        for(int i=8;i<n;i++)cin>>mins[i];
        assert(cin);
        for(int k=8;k<n;k++){
            a.k=k;
            a.goal[0]=mins[k];
            a.goal[1]=0;
            while(i64(a.goal[1]+1)*(a.goal[1]+1)*n*n*n<=i64(f)*f*k*k*k)a.goal[1]++;
            a.goal[2]=f*(2*n-3*(n-k))/(2*n);
            for(int m=0;m<(1<<n);m++)if(__builtin_popcount(m)==k){
                a.mask=m;jobs.push_back(a);
            }
        }
    }
    vector<Result> res(jobs.size());
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<(int)jobs.size();i++)res[i]=solve(jobs[i]);
    cout<<"n,k,mask,table,normalized,tangent,table_edit,normalized_edit,tangent_edit\n";
    for(size_t j=0;j<jobs.size();j++){
        auto &a=jobs[j];auto &r=res[j];
        cout<<a.n<<","<<a.k<<","<<a.mask;
        for(int d:r.dist)cout<<","<<d;
        for(int i=0;i<3;i++){
            cout<<",";
            for(int t=0;t<r.dist[i];t++)cout<<(t?"-":"")<<r.edges[i][t];
        }
        cout<<"\n";
    }
}
