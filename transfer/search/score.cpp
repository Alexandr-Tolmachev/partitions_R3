#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
struct V{double x[3];int t[3];};
struct Row{double a[3];double b;int j;};
void cross(const double *x,const double *y,double *z){for(int i=0;i<3;i++)z[i]=x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3];}
double dot(const double*x,const double*y){return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];}
extern "C" int score(int m,int k,const double* carrier,const double* f,double* val,double* grad){
 std::fill(grad,grad+k*k*4,0.);
 for(int i=0;i<k;i++){
  std::vector<Row> R;for(int u=0;u<m;u++)R.push_back({{carrier[4*u],carrier[4*u+1],carrier[4*u+2]},carrier[4*u+3],-1});
  for(int j=0;j<k;j++)if(i!=j){Row r;r.j=j;r.b=f[4*i+3]-f[4*j+3];for(int c=0;c<3;c++)r.a[c]=f[4*j+c]-f[4*i+c];R.push_back(r);}
  std::vector<V> verts;
  for(int a=0;a<(int)R.size();a++)for(int b=a+1;b<(int)R.size();b++){
   double ab[3];cross(R[a].a,R[b].a,ab);
   for(int c=b+1;c<(int)R.size();c++){
    double det=dot(ab,R[c].a);if(std::abs(det)<1e-10)continue;
    double bc[3],ca[3];cross(R[b].a,R[c].a,bc);cross(R[c].a,R[a].a,ca);
    V v={{0,0,0},{a,b,c}};for(int h=0;h<3;h++)v.x[h]=(R[a].b*bc[h]+R[b].b*ca[h]+R[c].b*ab[h])/det;
    bool ok=true;for(auto&r:R)if(dot(r.a,v.x)>r.b+1e-9){ok=false;break;}if(ok)verts.push_back(v);
   }
  }
  val[i]=0;int ia=-1,ib=-1;
  for(int l=0;l<(int)verts.size();l++)for(int r=0;r<l;r++){double s=0;for(int h=0;h<3;h++)s+=std::pow(verts[l].x[h]-verts[r].x[h],2);
   if(s>val[i]){val[i]=s;ia=l;ib=r;}}
  if(ia<0)continue;
  for(int side=0;side<2;side++){
   auto &v=verts[side?ib:ia],&w=verts[side?ia:ib];double d[3];for(int h=0;h<3;h++)d[h]=2*(v.x[h]-w.x[h]);
   for(int u=0;u<3;u++){auto &p=R[v.t[u]];if(p.j<0)continue;double crossBC[3];cross(R[v.t[(u+1)%3]].a,R[v.t[(u+2)%3]].a,crossBC);double t=dot(d,crossBC)/dot(p.a,crossBC);
    for(int h=0;h<4;h++){double g=t*(h<3?v.x[h]:1);grad[(i*k+i)*4+h]+=g;grad[(i*k+p.j)*4+h]-=g;}
   }
  }
 }
 return 1;
}
