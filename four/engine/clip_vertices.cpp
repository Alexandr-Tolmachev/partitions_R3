#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <vector>
using I=int64_t;
using P=std::array<I,4>;
using V=std::array<I,3>;
using H=__int128;
struct Vertex{P p;std::array<uint64_t,3> active;};
static H gcd128(H a,H b){if(a<0)a=-a;if(b<0)b=-b;while(b){H c=a%b;a=b;b=c;}return a;}
static bool independent(P a,P b){return a[1]*b[2]!=a[2]*b[1]||a[2]*b[0]!=a[0]*b[2]||a[0]*b[1]!=a[1]*b[0];}
static bool edge(const std::array<uint64_t,3>& both,const std::vector<P>& planes){
 int first=-1;for(int block=0;block<3;block++){auto mask=both[block];while(mask){
  int j=64*block+__builtin_ctzll(mask);mask&=mask-1;
  if(first<0)first=j;else if(independent(planes[first],planes[j]))return true;
 }}return false;
}
extern "C" int vertices(int m,const I* input,int cap,I* out){
 const I S=200000000;std::vector<P> planes;
 for(int a=0;a<3;a++)for(int sign:{-1,1}){P r={0,0,0,S};r[a]=sign;planes.push_back(r);}
 for(int i=0;i<m;i++){P r;std::copy_n(input+4*i,4,r.begin());
  for(int j=0;j<3;j++)if(r[j]<-64||r[j]>64)return -2;
  if(r[3]<-100000000000LL||r[3]>100000000000LL)return -2;
  if(std::find(planes.begin(),planes.end(),r)==planes.end())planes.push_back(r);}
 if(planes.size()>192)return -2;
 std::vector<Vertex> verts;
 for(int i=0;i<8;i++){Vertex v{{0,0,0,1},{0,0,0}};for(int j=0;j<3;j++){
  int sign=(i>>j)&1;v.p[j]=(2*sign-1)*S;v.active[0]|=uint64_t(1)<<(2*j+sign);
 }verts.push_back(v);}
 for(size_t j=6;j<planes.size();j++){
  P r=planes[j];std::vector<int> in,outside;std::vector<H> s;std::vector<Vertex> next;uint64_t bit=uint64_t(1)<<(j%64);
  for(size_t v=0;v<verts.size();v++){auto& w=verts[v];auto p=w.p;H h=H(p[0])*r[0]+H(p[1])*r[1]+H(p[2])*r[2]-H(p[3])*r[3];s.push_back(h);
   if(h==0)w.active[j/64]|=bit;
   if(h<=0)next.push_back(w);
   if(h<0)in.push_back(v);else if(h>0)outside.push_back(v);}
  if(outside.empty())continue;
  for(int a:in)for(int b:outside){std::array<uint64_t,3> mask;for(int k=0;k<3;k++)mask[k]=verts[a].active[k]&verts[b].active[k];
   if(!edge(mask,planes))continue;
   std::array<H,4> raw;H d=0;for(int k=0;k<4;k++){raw[k]=s[b]*verts[a].p[k]-s[a]*verts[b].p[k];d=gcd128(d,raw[k]);}
   Vertex w{{0,0,0,0},mask};for(int k=0;k<4;k++){H q=raw[k]/d;if(q>INT64_MAX||q<INT64_MIN)return -3;w.p[k]=I(q);}
   w.active[j/64]|=bit;next.push_back(w);
  }
  verts.swap(next);
 }
 std::map<P,int> distinct;for(auto& v:verts)distinct[v.p]=1;
 if((int)distinct.size()>cap)return -1;
 int n=0;for(auto& entry:distinct){std::copy(entry.first.begin(),entry.first.end(),out+4*n);n++;}return n;
}
