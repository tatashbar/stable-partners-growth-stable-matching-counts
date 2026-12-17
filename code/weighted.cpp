// Chronological enumeration for the one-sided weighted bound.
// One event is a nonempty mask of core participants plus an external bit.
// A loop joins two external bits in time order and makes them internal.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error This verifier requires assertions.
#endif
using namespace std;
using Count = int64_t;
using Edge = pair<int,int>;
int n, deg[4], posn[4], lastswap[4], mask[12];
int target[] = {1,4,7,10};
Edge linkpos[4];
Count countby[6], best[6], lim;
int hist[4096];
// The cutoff bits encode all ideals. Two ideals contribute if their
// restrictions to the remaining external events agree.
void loops(const vector<int>& cuts, int outside, int available, int k) {
    assert(k>=0 && k<=4);
    Count score=0;
    for(int x:cuts) score+=1+2*hist[x & outside]++;
    for(int x:cuts) hist[x & outside]=0;
    ++countby[k];
    best[k]=max(score,best[k]);
    Count local=lim;
    for(int j=0;j<k;++j) local*=7;
    assert(score*score<=local);
    if(score*score!=local) assert(50*score*score<=(50-n-k)*local);
    if(score*score==local) {
        assert(k==0 && n==2 && deg[0]==deg[1]);
        const int d=deg[0];
        assert(__builtin_popcount((unsigned)outside)==2*d-2);
        assert((int)cuts.size()==(d==2?5:8));
        // A good two-slot core has a common first or last internal
        // event. The good three-slot cores have one internal swap.
        int common=0;
        for(int s=0;s<2*d-1;++s) {
            if(!(outside & (1<<s))) {
                ++common;
                assert(mask[s]==3);
                if(d==2) assert(s==0 || s==2);
            } else assert(mask[s]==1 || mask[s]==2);
        }
        assert(common==1);
    }
    while(available){
        int a=__builtin_ctz(available);
        available^=1<<a;
        for(int rest=available;rest;rest&=rest-1) {
            int b=__builtin_ctz(rest);
            // Immediate repetition of an internal swap is impossible.
            if(mask[a]==mask[b] && __builtin_popcount(mask[a])==1) {
                int seen=0;
                for(int i=a+1;i<b;++i) seen|=mask[i];
                if(!(seen & mask[a])) continue;
            }
            vector<int> keep;
            keep.reserve(cuts.size());
            for(int s:cuts) if((s & (1<<a)) || !(s & (1<<b))) keep.push_back(s);
            loops(keep,outside^(1<<a)^(1<<b),available^(1<<b),k+1);
        }
    }
}
void ideals(int j,int end,int closed,int bits,vector<int>& out) {
    if(j==end) {out.push_back(bits);return;}
    ideals(j+1,end,closed|mask[j],bits,out);
    if(!(closed&mask[j])) ideals(j+1,end,closed,bits|(1<<j),out);
}
void words(int j,int free_core,int remaining,int ext) {
    if(!remaining){
        vector<int> cuts;
        ideals(0,j,0,0,cuts);
        loops(cuts,ext,ext,0);
        return;
    }
    for(int group=free_core;group;group=(group-1)&free_core) {
        bool ok=true;
        for(int i=1;i<n;++i) {
            bool x=(group&1)&&posn[0]==linkpos[i].first;
            bool y=(group&(1<<i))&&posn[i]==linkpos[i].second;
            if(x!=y) ok=false;
        }
        if(!ok) continue;
        int total=__builtin_popcount(group);
        for(int external=0;external<=1;++external) {
            if(!external&&total<2)continue;
            if(!external&&total==2){
                bool undo=true;
                for(int i=0;i<n;++i) if((group>>i&1)&&lastswap[i]!=group) undo=false;
                if(undo)continue;
            }
            int save[4],live=free_core;
            copy_n(lastswap,4,save);
            mask[j]=group;
            for(int i=0;i<n;++i) if(group>>i&1) {
                lastswap[i]=external?0:group;
                if(++posn[i]==deg[i])live^=1<<i;
            }
            words(j+1,live,remaining-total,ext|(external<<j));
            for(int i=0;i<n;++i) if(group>>i&1) --posn[i];
            copy_n(save,4,lastswap);
        }
    }
}
void links(int j,int exceptions,int used) {
    if(j==n){
        int s=0;
        for(int i=0;i<n;++i)s+=deg[i];
        words(0,(1<<n)-1,s,0);
        return;
    }
    for(int a=0;a<deg[0];++a) for(int b=0;b<deg[j];++b) {
        if(j>1 && Edge(a,b)<linkpos[j-1])continue;
        if(n==4 && (used>>a&1))continue;
        bool other=deg[j]==3&&b!=1;
        if(other && (exceptions || a!=1 || deg[0]!=3)) continue;
        linkpos[j]={a,b};
        links(j+1,exceptions+other, used|(1<<a));
    }
}
void run(int size,int center,int leaf,vector<Count> expected) {
    n=size;
    lim=1;
    fill_n(countby,6,0);
    fill_n(best,6,0);
    for(int i=0;i<n;++i) {
        deg[i]=i?leaf:center;
        lim*=target[deg[i]];
        cout<<deg[i];
    }
    links(1,0,0);
    cout<<" | chronology counts";
    for(int i=0;i<6;++i) if(countby[i])cout<<" "<<countby[i];
    cout<<" | maximum squared norms";
    for(int i=0;i<6;++i) {
        if(countby[i])cout<<" "<<best[i];
        assert(best[i]==(i<(int)expected.size()?expected[i]:0));
    }
    cout<<endl;
}
int main(){
    run(2,2,2,{7,16});
    run(2,1,3,{6,16});
    run(2,2,3,{8,20,36});
    run(2,3,3,{10,25,64});
    run(3,1,3,{16,25,64});
    run(3,2,3,{25,57,144,144});
    run(3,3,3,{29,72,160,256});
    run(4,3,3,{78,196,432,1024,1024});
}
