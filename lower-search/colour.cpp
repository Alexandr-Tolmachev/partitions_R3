// Exact four-colourability of a simple graph on at most 256 vertices.
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>
using Word=unsigned __int128;
struct Bits{
 Word l=0,h=0;
 Bits(Word v=0):l(v){} Bits(Word x,Word y):l(x),h(y){}
 operator bool()const{return l||h;}
 friend Bits operator<<(Bits x,int i){return i>=128?Bits(0,x.l<<(i-128)):i==0?x:Bits(x.l<<i,(x.h<<i)|(x.l>>(128-i)));}
 friend Bits operator~(Bits x){return Bits(~x.l,~x.h);}
 friend Bits operator&(Bits a,Bits b){return Bits(a.l&b.l,a.h&b.h);}
 Bits& operator&=(Bits b){l&=b.l;h&=b.h;return *this;}
 Bits& operator|=(Bits b){l|=b.l;h|=b.h;return *this;}
 Bits& operator^=(Bits b){l^=b.l;h^=b.h;return *this;}
 friend Bits operator^(Bits a,Bits b){return Bits(a.l^b.l,a.h^b.h);}
};
int countword(Word x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int countbits(Bits x){return countword(x.h)+countword(x.l);}
int firstword(Word x){return (uint64_t)x?__builtin_ctzll((uint64_t)x):64+__builtin_ctzll((uint64_t)(x>>64));}
int firstbit(Bits x){return x.l?firstword(x.l):128+firstword(x.h);}
struct Solver {
 std::array<Bits,256> adj{};
 uint64_t nodes=0;
 int n; int* colors=nullptr;
 bool visit(Bits pending, std::array<Bits,4> blocked, int used) {
  ++nodes;
  while (pending) {
   // Resolve forced vertices first. A vertex in all four blocked sets is impossible.
   if (pending & blocked[0] & blocked[1] & blocked[2] & blocked[3]) return false;
   bool forced=false;
   for(int c=0;c<4;c++){
    Bits avail=pending & ~blocked[c];
    for(int d=0;d<4;d++)if(d!=c)avail &= blocked[d];
    if(!avail) continue;
    int v=firstbit(avail);
    if(colors)colors[v]=c; pending ^= Bits(1)<<v; blocked[c]|=adj[v]; used=std::max(used,c+1);forced=true;break;
   }
   if(!forced)break;
  }
  if(!pending)return true;
  int vertex=-1,best=-1; Bits choices=pending;
  while(choices){
   int v=firstbit(choices); Bits bit=Bits(1)<<v; choices^=bit;
   int sat=0;for(auto b:blocked)sat+=bool(b&bit);
   int score=sat*256+countbits(adj[v]&pending);
   if(score>best){best=score;vertex=v;}
  }
  Bits bit=Bits(1)<<vertex;
  for(int c=0;c<4 && c<=used;c++)if(!(blocked[c]&bit)){
   auto next=blocked;next[c]|=adj[vertex];
   if(visit(pending^bit,next,std::max(c+1,used))){if(colors)colors[vertex]=c;return true;}
  }
  return false;
 }
};
extern "C" long long getcolor(int n,int edges,const int* pairs,int* colors){
 if(n<=0||n>256)return 0;
 Solver s;s.n=n;s.colors=colors;
 for(int k=0;k<edges;k++){
  int a=pairs[2*k],b=pairs[2*k+1];
  if(a<0||b<0||a>=n||b>=n||a==b)return 0;
  s.adj[a]|=Bits(1)<<b;s.adj[b]|=Bits(1)<<a;
 }
 Bits all;for(int i=0;i<n;i++)all|=Bits(1)<<i;
 bool ok=s.visit(all,{},0);return ok?(long long)s.nodes:-(long long)s.nodes;
}

extern "C" long long solve(int n,int edges,const int* pairs){return getcolor(n,edges,pairs,nullptr);}
