#include <array>
#include <cstdint>
#include <vector>
#include <numeric>
#include <cstdlib>
#include <algorithm>
#include <set>
using I = int64_t;
using P = std::array<I,4>;
using V = std::array<I,3>;
static V cross(const P& a, const P& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
// Coordinates are homogeneous. The caller adds six bounding cube facets.
extern "C" int vertices(int m,const I* input,int capacity,I* output) {
    std::vector<P> rows(m);
    for (int i=0;i<m;++i) {
        std::copy_n(input+4*i,4,rows[i].begin());
        for (int k=0;k<3;++k) if (rows[i][k]<-64 || rows[i][k]>64) return -2;
        if (rows[i][3]<-100000000000LL || rows[i][3]>100000000000LL) return -2;
    }
    std::set<P> result;
    for (int i=0;i<m;++i) for (int j=0;j<i;++j) {
        const auto& a=rows[i]; const auto& b=rows[j]; auto ab=cross(a,b);
        for (int k=0;k<j;++k) {
            const auto& c=rows[k];
            I det=c[0]*ab[0]+c[1]*ab[1]+c[2]*ab[2];
            if (!det) continue;
            auto bc=cross(b,c), ca=cross(c,a); P p;
            for (int t=0;t<3;++t) p[t]=a[3]*bc[t]+b[3]*ca[t]+c[3]*ab[t];
            p[3]=det;
            if (det<0) for(auto& z:p) z=-z;
            bool ok=true;
            for (const auto& r:rows)
                if (r[0]*p[0]+r[1]*p[1]+r[2]*p[2]>r[3]*p[3]) {ok=false;break;}
            if (ok) {
                I g=0;for(auto z:p)g=std::gcd(g,z);for(auto& z:p)z/=g;
                result.insert(p);
            }
        }
    }
    if (static_cast<int>(result.size())>capacity) return -1;
    int i=0;
    for(const auto& p:result) {std::copy(p.begin(),p.end(),output+4*i);++i;}
    return i;
}
