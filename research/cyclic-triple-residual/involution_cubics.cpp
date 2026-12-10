// All rational embedded twisted cubics with nontrivial diagonal involution at 13.
#include <array>
#include <iostream>
#include <vector>
using Point = std::array<int,3>;
constexpr int p=13, k=10;
int powers[p][7], inverse[p];
int mod(int n) { n%=p; return n<0?n+p:n; }
int xpart(const Point &x) {
    return mod(powers[x[0]][6]+powers[x[1]][6]+powers[x[2]][6]+k*powers[x[0]][3]*powers[x[2]][3]);
}
int ypart(const Point &y) {
    return mod(powers[y[0]][6]+powers[y[1]][6]+powers[y[2]][6]);
}
int mixed42(const Point &x,const Point &y) {
    return mod(k*(powers[x[0]][3]*x[1]*y[0]*y[1]+x[0]*powers[x[2]][3]*y[1]*y[2]+
                  x[1]*powers[x[2]][3]*y[0]*y[1]));
}
int mixed24(const Point &x,const Point &y) {
    return mod(k*(powers[x[0]][2]*y[0]*y[1]*powers[y[2]][2]+x[0]*x[1]*powers[y[1]][3]*y[2]));
}
Point scaled_sum(const Point &a,int z,const Point &b) {
    return {mod(a[0]+z*b[0]),mod(a[1]+z*b[1]),mod(a[2]+z*b[2])};
}
int dot(const Point &a,const Point &b) {
    return mod(a[0]*b[0]+a[1]*b[1]+a[2]*b[2]);
}
bool parallel(const Point &a,const Point &b) {
    return mod(a[0]*b[1]-a[1]*b[0])==0 && mod(a[0]*b[2]-a[2]*b[0])==0 && mod(a[1]*b[2]-a[2]*b[1])==0;
}
int main() {
    for(int a=0;a<p;a++) {
        powers[a][0]=1;
        for(int j=1;j<=6;j++)powers[a][j]=mod(a*powers[a][j-1]);
        for(int b=1;b<p;b++)if(mod(a*b)==1)inverse[a]=b;
    }
    std::vector<Point> vectors,directions,xends,yends;
    for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++) {
        Point v{a,b,c};
        if(a+b+c==0)continue;
        vectors.push_back(v);
        if((a?a:(b?b:c))!=1)continue;
        directions.push_back(v);
        if(!xpart(v))xends.push_back(v);
        if(!ypart(v))yends.push_back(v);
    }
    long long tests=0, hits=0;
    const Point zero{};
    for(const auto &P:xends) {
        Point dx{mod(6*powers[P[0]][5]+3*k*powers[P[0]][2]*powers[P[2]][3]),
                 mod(6*powers[P[1]][5]),
                 mod(6*powers[P[2]][5]+3*k*powers[P[2]][2]*powers[P[0]][3])};
        for(const auto &V:directions) {
            const int left=mixed42(P,V);
            for(const auto &U:vectors) {
                if(mod(dot(dx,U)+left)!=0 || parallel(U,P))continue;
                for(const auto &Q:yends) {
                    if(parallel(V,Q))continue;
                    const int dy=mod(6*(powers[Q[0]][5]*V[0]+powers[Q[1]][5]*V[1]+powers[Q[2]][5]*V[2]));
                    const int right=mixed24(U,Q);
                    if(!dy && right)continue;
                    const int first=dy?mod(-right*inverse[dy]):1;
                    const int last=dy?first:p-1;
                    for(int q=first;q<=last;q++) {
                        if(!q)continue;
                        const Point qvec=scaled_sum(zero,q,Q);
                        ++tests;
                        bool ok=true;
                        for(int z=1;z<=6 && ok;z++) {
                            const Point A=scaled_sum(P,z,U), B=scaled_sum(V,z,qvec);
                            ok=mod(xpart(A)+z*mixed42(A,B)+z*z*mixed24(A,B)+z*z*z*ypart(B))==0;
                        }
                        if(!ok)continue;
                        ++hits;
                        for(int i=0;i<3;i++)std::cout<<P[i]<<" 0 "<<U[i]<<" 0 ";
                        for(int i=0;i<3;i++)std::cout<<"0 "<<V[i]<<" 0 "<<qvec[i]<<' ';
                        std::cout<<'\n';
                    }
                }
            }
        }
    }
    std::cerr<<xends.size()<<" X endpoints, "<<yends.size()<<" Y endpoints, "<<tests
             <<" after endpoint derivatives, "<<hits<<" twisted cubics\n";
}
