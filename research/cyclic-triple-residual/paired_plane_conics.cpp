// Smooth conic factors on planes with three disjoint coordinate pairs, over F13.
#include <array>
#include <vector>
#include <iostream>
#include <algorithm>
#include <cstdint>
using namespace std;
constexpr int p=13, N=p*p+p+1;
using Triple=array<int,3>;
using Six=array<int,6>;
using Mask=array<uint64_t,(N+63)/64>;
int mod(int a){return (a%p+p)%p;}
int cube(int a){return mod(a*a*a);}
int pow6(int a){return mod(cube(a)*cube(a));}
int sextic(Six c){
    auto [X,x,w,y,a,b]=c;
    return mod(pow6(X)+pow6(x)+pow6(w)+pow6(y)+pow6(a)+pow6(b)
      +10*(cube(X)*x*y*a+cube(X)*cube(w)+X*X*y*a*b*b+X*x*cube(a)*b+X*cube(w)*a*b+x*cube(w)*y*a));
}
struct Conic{Mask points; Six eq;};
vector<Conic> bucket[N][N];
vector<Triple> pts;
void prepare(){
    for(int i=0;i<p;i++)for(int j=0;j<p;j++)pts.push_back({1,i,j});
    for(int i=0;i<p;i++)pts.push_back({0,1,i});
    pts.push_back({0,0,1});
    // Permute point order to distribute the first two pivots across lines.
    rotate(pts.begin(),pts.begin()+37,pts.end());
    Six q{};
    for(int pivot=0;pivot<6;pivot++){
        q.fill(0);q[pivot]=1;
        do{
            auto [a,b,c,d,e,f]=q; // diagonal then st,su,tu
            if(mod(4*a*b*c+d*e*f-a*f*f-b*e*e-c*d*d)){
                Mask mask{};int first=-1,second=-1;
                for(int i=0;i<N;i++){
                    auto [s,t,u]=pts[i];
                    if(!mod(a*s*s+b*t*t+c*u*u+d*s*t+e*s*u+f*t*u)){
                        mask[i/64]|=1ULL<<(i%64);
                        if(first<0)first=i;else if(second<0)second=i;
                    }
                }
                bucket[first][second].push_back({mask,q});
            }
            int j=5;while(j>pivot && ++q[j]==p){q[j]=0;j--;}
            if(j==pivot)break;
        }while(true);
    }
}
int main(){
    prepare();
    long planes=0,whole=0,hits=0;
    Six perm={0,1,2,3,4,5};
    do{
        if(!(perm[0]<perm[2]&&perm[2]<perm[4]&&perm[0]<perm[1]&&perm[2]<perm[3]&&perm[4]<perm[5]))continue;
        for(int a=0;a<=p;a++)for(int b=0;b<=p;b++)for(int c=0;c<=p;c++){
            Triple slope={a,b,c};
            auto coord=[&](Triple v){Six x{};for(int k=0;k<3;k++){
                x[perm[2*k]]=slope[k]==p?0:v[k];
                x[perm[2*k+1]]=slope[k]==p?v[k]:mod(slope[k]*v[k]);
            }return x;};
            bool axis=false;
            for(int k=0;k<3;k++){Triple v{};v[k]=1;auto x=coord(v);if(x[2]&&count(x.begin(),x.end(),0)==5)axis=true;}
            if(axis)continue;
            ++planes;Mask mask{};vector<int> zeros;
            for(int i=0;i<N;i++)if(!sextic(coord(pts[i]))){mask[i/64]|=1ULL<<(i%64);zeros.push_back(i);}
            if(zeros.size()==N){++whole;continue;}
            if(zeros.size()<p+1)continue;
            for(int i:zeros)for(int j:zeros)if(i<j)for(auto &con:bucket[i][j]){
                bool fits=true;for(unsigned w=0;w<mask.size();w++)fits &= !(con.points[w]&~mask[w]);
                if(!fits)continue;
                ++hits;
                for(int z:perm)cout<<z<<' ';
                for(int z:slope)cout<<z<<' ';
                for(int z:con.eq)cout<<z<<' ';
                cout<<'\n';
            }
        }
    }while(next_permutation(perm.begin(),perm.end()));
    cerr<<planes<<" presentations, "<<whole<<" whole, "<<hits<<" factors\n";
}
