// Enumerate RREF base lines and monic orbit conics over the indicated prime field.
#include <array>
#include <iostream>
#include <string>
#include <vector>
using Row = std::array<int,5>;
#ifndef PRIME
#define PRIME 11
#endif
constexpr int p=PRIME;
static_assert(p==11 || p==13 || p==17 || p==19);
int mod(int x){return (x%p+p)%p;}
int cube(int x){return mod(x*x*x);}
int sixth(int x){return mod(cube(x)*cube(x));}
struct Value {int C,beta;};
Value value(Row a){
    auto [X,x,y,h,b]=a;
    constexpr int k=p==11?7:p==13?10:p==17?8:17; // 7*k=5 modulo p
    static_assert(7*k%p==5);
    return {mod(sixth(X)+sixth(x)+sixth(y)+sixth(h)+sixth(b)
        +k*(cube(X)*x*y*h+X*X*y*h*b*b+X*x*cube(h)*b)),
        mod(k*(cube(X)+X*h*b+x*y*h))};
}
int main(int argc,char** argv){
    const bool include_singular=argc==2 && std::string(argv[1])=="--all";
    std::vector<int> roots[p]; for(int i=0;i<p;i++) roots[cube(i)].push_back(i);
    long lines=0,norm=0,matched=0,smooth=0;
    for(int i=0;i<4;i++) for(int j=i+1;j<5;j++){
        Row a{},b{}; a[i]=b[j]=1;
        std::vector<int*> free;
        for(int l=i+1;l<5;l++) if(l!=j) free.push_back(&a[l]);
        for(int l=j+1;l<5;l++) free.push_back(&b[l]);
        do{
            ++lines;
            auto at=[&](int t){Row v;for(int l=0;l<5;l++) v[l]=mod(a[l]+t*b[l]);return value(v);};
            auto v0=value(a),vi=value(b);
            for(int m:roots[v0.C]) for(int n:roots[vi.C]) for(int m1:roots[at(1).C]){
            int s=mod(m1-m-n);
            bool ok=true;
            for(int t=2;t<=5&&ok;t++) ok=cube(mod(m+s*t+n*t*t))==at(t).C;
            if(ok){
                ++norm;
                for(int u=0;u<p;u++) if(mod(cube(u)-3*u*m)==v0.beta)
                for(int v=0;v<p;v++) if(mod(cube(v)-3*v*n)==vi.beta){
                    bool match=true;
                    for(int t=1;t<=2;t++){int L=mod(u+t*v);match &= mod(cube(L)-3*L*(m+s*t+n*t*t))==at(t).beta;}
                    if(!match)continue;
                    ++matched;
                    const bool regular=mod(4*(4*m-u*u)*(4*n-v*v)-(2*s-u*v)*(2*s-u*v))!=0;
                    smooth+=regular;
                    if(!regular && !include_singular)continue;
                    for(int l:a)std::cout<<l<<' ';
                    for(int l:b)std::cout<<l<<' ';
                    std::cout<<u<<' '<<v<<' '<<m<<' '<<s<<' '<<n<<'\n';
                }
            }
            }
            unsigned h=0;while(h<free.size() && ++*free[h]==p){*free[h]=0;++h;}
            if(h==free.size()) break;
        }while(true);
    }
    std::cerr<<lines<<" lines, "<<norm<<" norm quadratics, "<<matched<<" factors, "<<smooth<<" smooth conics\n";
}
