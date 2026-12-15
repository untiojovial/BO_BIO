// Integer decision oracle. Orders are permutations of at most ten IDs.
// A bit in a 64-bit witness represents one of at most 45 discordances.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>
namespace {
constexpr int N=10, M=16, E=45;
using V=std::array<int,N>;
using Bits=uint64_t;
struct Edge { int u,v; };
int idx(int x){return __builtin_ctz(x);}
struct Box {
    V succ{};
    Box(int n,const int* lo,const int* hi){
        for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            if(hi[i]<lo[j]) succ[i]|=1<<j;
    }
};
struct Pair {
    int p=0, active=0, nc=0;
    V pred{},components{};
    Bits bit[N][N]{};
    Edge arcs[E]{};
    Pair(int n,const V& rank,const V& b){
        V adj{};
        // Longest span in b first, so any prefix of a closed witness is closed.
        for(int d=n-1;d>0;--d)for(int j=0;j+d<n;++j){
            int u=b[j],v=b[j+d];
            if(rank[u]<rank[v])continue;
            arcs[p]={u,v};
            bit[u][v]=Bits(1)<<p++;
            pred[v]|=1<<u;
            active|=(1<<u)|(1<<v);
            adj[u]|=1<<v;
            adj[v]|=1<<u;
        }
        // Realize disjoint components separately, then merge by scalar value.
        for(int rem=active;rem;){
            int todo=rem&-rem,mask=0;
            while(todo){
                int v=idx(todo);
                mask|=1<<v;
                todo=(todo|adj[v])&~mask;
            }
            components[nc++]=mask; rem&=~mask;
        }
    }
    struct DP {
        const Pair& pair;
        const V& succ;
        int8_t memo[1<<N],last[1<<N];
        int solve(int mask){
            if(memo[mask]>=0)return memo[mask];
            int best=-1;
            for(int t=mask;t;t&=t-1){
                int v=idx(t);
                if(succ[v]&mask)continue;
                int score=solve(mask^(1<<v))+__builtin_popcount(pair.pred[v]&mask);
                if(score>best){best=score; last[mask]=v;}
            }
            return memo[mask]=best;
        }
    };
    int maximum(const Box& box,Bits* witness=nullptr,bool exact=false)const{
        int forbidden=0;
        Bits possible=(Bits(1)<<p)-1;
        V available{};
        for(int t=active;t;t&=t-1){
            int v=idx(t);
            available[v]=pred[v]&~box.succ[v];
            int bad=pred[v]&box.succ[v];
            forbidden+=__builtin_popcount(bad);
            for(;bad;bad&=bad-1)possible&=~bit[idx(bad)][v];
        }
        if(!exact && 2*forbidden>=p)return 0;
        bool closed=true;
        if(forbidden)for(int t=active;t;t&=t-1){
            int v=idx(t);
            for(int z=available[v];z;z&=z-1)
                if(available[idx(z)]&~available[v])closed=false;
        }
        if(closed){
            if(witness)*witness=possible;
            return p-forbidden;
        }
        DP dp{*this,box.succ,{},{}};
        std::fill_n(dp.memo,active+1,-1);dp.memo[0]=0;
        int score=0;
        Bits sat=0;
        for(int i=0;i<nc;++i){
            int mask=components[i];
            score+=dp.solve(mask);
            if(witness)while(mask){
                int v=dp.last[mask];
                for(int t=pred[v]&mask;t;t&=t-1)sat|=bit[idx(t)][v];
                mask^=1<<v;
            }
        }
        if(witness)*witness=sat;
        return score;
    }
};
struct Solver {
    int n,m;
    V order[M]{};
    std::vector<Pair> pairs[M];
    Solver(int n,int m,const int* rows):n(n),m(m){
        if(n<1||n>N||m<1||m>M)throw std::invalid_argument("dimensions");
        for(int a=0;a<m;++a)std::copy_n(rows+n*a,n,order[a].begin());
        for(int a=0;a<m;++a){
            V rank{};
            for(int j=0;j<n;++j)rank[order[a][j]]=j;
            for(int b=0;b<m;++b)if(order[a]!=order[b])
                pairs[a].emplace_back(n,rank,order[b]);
        }
    }
    // Return 1 possible, 0 impossible, -1 unresolved. Constraints always
    // point along a. The earliest feasible leaf origins form the trial vector.
    int possible(int a,const int* lo,const int* hi,V& deps,int& left)const{
        V l{},h{};
        for(int j=0;j<n;++j){
            int x=order[a][j];l[x]=lo[x];
            for(int t=deps[x];t;t&=t-1)l[x]=std::max(l[x],h[idx(t)]+1);
            h[x]=l[x]+(x!=0);
            if(h[x]>hi[x])return 0;
        }
        if(!left)return -1;
        if(left>0)--left;
        Box leaf(n,l.data(),h.data());
        Edge clause[E],temp[E];
        int len=E+1;
        for(auto& q:pairs[a]){
            Bits witness=0;
            if(2*q.maximum(leaf,&witness)<=q.p)continue;
            int k=0;
            for(int r=q.p/2+1;r;--r){
                Edge e=q.arcs[__builtin_ctzll(witness)];
                witness&=witness-1;
                // Reverse u->v by forcing v strictly before u.
                if(h[e.v]+1+(e.u!=0)<=hi[e.u])temp[k++]=e;
            }
            if(!k)return 0;
            if(k<len){len=k;std::copy_n(temp,k,clause);}
        }
        if(len>E)return 1;
        for(int j=0;j<len;++j){
            auto e=clause[j];
            deps[e.u]|=1<<e.v;
            int outcome=possible(a,lo,hi,deps,left);
            deps[e.u]^=1<<e.v;
            if(outcome)return outcome;
        }
        return 0;
    }
    int status(const int* l,const int* h,int limit)const{
        Box box(n,l,h);
        for(int a=0;a<m;++a){
            bool ok=true;
            for(auto& q:pairs[a])if(2*q.maximum(box)>q.p){ok=false;break;}
            if(ok)return a;
        }
        bool full=true;
        for(int i=1;i<n;++i)if(h[i]-l[i]>1)full=false;
        if(full)return -1;
        V deps{};
        for(int a=0;a<m;++a)if(possible(a,l,h,deps,limit))return -2;
        return -1;
    }
    int risks(const int* l,const int* h,int *r)const{
        Box box(n,l,h);int best=100;
        for(int a=0;a<m;++a){
            r[a]=0;
            for(auto& q:pairs[a])r[a]=std::max(r[a],2*q.maximum(box,nullptr,true)-q.p);
            best=std::min(best,r[a]);
        }
        return best;
    }
};
void cell(int z,int level,int& l,int& h){
    if(!level){l=-1000000000;h=-l;return;}
    int w=1<<(3-level);
    l=z-((z%w+w)%w);h=l+w;
}
}
extern "C" {
Solver* create(int n,int m,int* x){try{return new Solver(n,m,x);}catch(...){return nullptr;}}
void release(Solver* s){delete s;}
int status(Solver* s,int* l,int* h,int cap){return s->status(l,h,cap);}
int risk(Solver* s,int* l,int* h,int* r){return s->risks(l,h,r);}

// Each row of z is a posterior fantasy. Plans are deletion-minimal
// approximations, never used for the actual stopping proof.
void batch(Solver* s,int draws,int* levels,int* z,int* perm,double* w,
           int mode,int* plans,double* scores){
    int n=s->n, l[N]={}, h[N]={}, r[M];
    if(mode<2){
        for(int b=0;b<draws;++b){
            int* row=z+b*n;
            for(int i=1;i<n;++i)cell(row[i],3,l[i],h[i]);
            bool pos=s->status(l,h,0)>=0;
            plans[b*n]=3;
            for(int j=0;j<n-1;++j){
                int i=perm[b*(n-1)+j],k=levels[i];
                for(;k<3;++k){
                    cell(row[i],k,l[i],h[i]);
                    if(pos?s->status(l,h,0)>=0:s->status(l,h,24)==-1)break;
                    if(mode==1){k=3;break;}
                }
                cell(row[i],k,l[i],h[i]);plans[b*n+i]=k;
            }
        }
        return;
    }
    std::vector<int> label(draws);
    if(mode==3)for(int b=0;b<draws;++b){
        for(int i=1;i<n;++i)cell(z[b*n+i],3,l[i],h[i]);
        s->risks(l,h,r);
        for(int a=0;a<s->m;++a)if(!r[a])label[b]|=1<<a;
    }
    for(int i=1;i<n;++i)cell(z[i],levels[i],l[i],h[i]);
    int base=s->risks(l,h,r);
    for(int i=1;i<n;++i){
        for(int k=levels[i]+1;k<=3;++k){
            double value=0;
            for(int b=0;b<draws;++b){
                cell(z[b*n+i],k,l[i],h[i]);
                if(mode==2)value+=w[b]*(base-s->risks(l,h,r));
                else if(w[b]>0){
                    double x=0,y=0,xy=0;
                    for(int t=0;t<draws;++t){
                        bool same=z[t*n+i]>=l[i]&&z[t*n+i]<h[i];
                        if(same)x+=w[t];
                        if(label[t]==label[b]){y+=w[t];if(same)xy+=w[t];}
                    }
                    value+=w[b]*(std::log(xy)-std::log(x)-std::log(y));
                }
            }
            scores[4*i+k]=value;
        }
        cell(z[i],levels[i],l[i],h[i]);
    }
}
}
