#include <set>
#ifdef INCIDENCE_CLIP
#include "clip_vertices.cpp"
#else
#include "vertices.cpp"
#endif
#include <map>
#include <tuple>
using Big=__int128;
using Wide=__int128;
constexpr I G=100000000, S=2*G;
static I divfloor(I n,I d){return n/d-(n%d<0);}
static I divbig(const Big& n,const Big& d){Big q=n/d;if(n%d<0)--q;return (I)q;}
static V key(const P& p){return {divfloor(p[0]+p[3],2*p[3]),divfloor(p[1]+p[3],2*p[3]),divfloor(p[2]+p[3],2*p[3])};}
static Big orient(const P& a,const P& b,const P& c,int i,int j){
 return Big(a[i])*(Big(b[j])*c[3]-Big(c[j])*b[3])-Big(a[j])*(Big(b[i])*c[3]-Big(c[i])*b[3])+Big(a[3])*(Big(b[i])*c[j]-Big(c[i])*b[j]);
}
static V mix(const std::vector<P>& pts,const int* idx,const I* weights,int m){
 Big den=2*G;for(int j=0;j<m;j++)den*=pts.at(idx[j])[3];
 V out;
 for(int k=0;k<3;k++){
  Big n=0;for(int j=0;j<m;j++)n+=den/(Big(2*G)*pts[idx[j]][3])*weights[j]*pts[idx[j]][k];
  out[k]=divbig(n,den);
 }
 return out;
}
extern "C" I score(int m,const I* in,int n,const char* col,int ne,const I* es,int nf,const I* fs,const I* apex) {
 try {
 std::set<P> rowset;for(int j=0;j<m;j++)rowset.insert({in[4*j],in[4*j+1],in[4*j+2],in[4*j+3]});
 for(int k=0;k<3;k++)for(int s:{-1,1}){P a={0,0,0,S};a[k]=s;rowset.insert(a);}
 std::vector<P> rows(rowset.begin(),rowset.end()),pts(rows.size()*4);int count=vertices(rows.size(),&rows[0][0],pts.size(),&pts[0][0]);if(count!=n||n<4)return -1;pts.resize(n);
 std::sort(pts.begin(),pts.end(),[](P a,P b){return key(a)<key(b);});
 std::array<std::vector<V>,4> groups;for(auto& g:groups)g.push_back({apex[0],apex[1],apex[2]});
 for(int i=0;i<n;i++){
  if(i&&key(pts[i-1])==key(pts[i]))return -2;
  if(col[i]<'0'||col[i]>'3')return -3;
  V out;for(int k=0;k<3;k++)out[k]=divfloor(pts[i][k],2*pts[i][3]);
  groups[col[i]-'0'].push_back(out);
 }
 std::vector<std::vector<int>> faces;std::set<std::vector<int>> known;std::set<std::pair<int,int>> edges;
 for(P r:rows){
  std::vector<int> face;
  for(int i=0;i<n;i++){const P& p=pts[i];if(Wide(r[0])*p[0]+Wide(r[1])*p[1]+Wide(r[2])*p[2]==Wide(r[3])*p[3])face.push_back(i);}
  if(face.size()<3||!known.insert(face).second)continue;
  int omit=0;for(int k=1;k<3;k++)if(abs(r[k])>abs(r[omit]))omit=k;
  int a=(omit+1)%3,b=(omit+2)%3;
  std::sort(face.begin(),face.end(),[&](int x,int y){
   auto& p=pts[x];auto& q=pts[y];Wide l=Wide(p[a])*q[3],h=Wide(q[a])*p[3];if(l!=h)return l<h;return Wide(p[b])*q[3]<Wide(q[b])*p[3];});
  int first=face[0];std::sort(face.begin()+1,face.end(),[&](int x,int y){return orient(pts[first],pts[x],pts[y],a,b)>0;});
  for(size_t j=0;j<face.size();j++)edges.insert(std::minmax(face[j],face[(j+1)%face.size()]));
  faces.push_back(face);
 }
 int ei=0,fi=0;
 for(auto [a,b]:edges)if(col[a]!=col[b]){
  if(ei>=ne||es[ei]<0||es[ei]>G)return -4;
  int v[2]={a,b};I w[2]={G-es[ei],es[ei]};ei++;V x=mix(pts,v,w,2);groups[col[a]-'0'].push_back(x);groups[col[b]-'0'].push_back(x);
 }
 for(const auto& face:faces){
  int changes=0;std::set<char> cols;for(size_t j=0;j<face.size();j++){changes+=col[face[j]]!=col[face[(j+1)%face.size()]];cols.insert(col[face[j]]);}
  if(changes<=2)continue;
  if(fi>=nf)return -5;
  int v[3];for(int k=0;k<3;k++){v[k]=fs[5*fi+k];if(std::find(face.begin(),face.end(),v[k])==face.end())return -6;}
  I w[]={fs[5*fi+3],fs[5*fi+4],G-fs[5*fi+3]-fs[5*fi+4]};if(std::min({w[0],w[1],w[2]})<0)return -7;
  V x=mix(pts,v,w,3);for(char c:cols)groups[c-'0'].push_back(x);fi++;
 }
 if(ei!=ne||fi!=nf)return -8;
 I z=3;
 for(auto& g:groups)for(size_t i=0;i<g.size();i++)for(size_t j=0;j<i;j++){I q=0;for(int k=0;k<3;k++){I d=abs(g[i][k]-g[j][k])+1;q+=d*d;}z=std::max(z,q);}
 return z;
 }catch(...){return -9;}
}
