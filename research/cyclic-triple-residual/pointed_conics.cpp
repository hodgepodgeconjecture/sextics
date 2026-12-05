// All smooth F13 conics on the sextic through one specified F13 point.
#include <cstdint>
#include <array>
#include <bit>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;
constexpr int p=13;
using Five=array<int,5>;
using Six=array<int,6>;
int mod(int x){return (x%p+p)%p;}
int cube(int x){return mod(x*x*x);}
int F(Six z){
    auto [X,x,w,y,a,b]=z;
    int val=0; for(int c:z)val+=cube(c)*cube(c);
    return mod(val+10*(cube(X)*x*y*a+cube(X)*cube(w)+X*X*y*a*b*b+X*x*cube(a)*b+X*cube(w)*a*b+x*cube(w)*y*a));
}
struct Plane {array<uint16_t,14> ray;};
int main(){
    array<int,p> inv{};
    for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
    int size=1;for(int j=0;j<5;j++)size*=p;
    Five zero{};
    vector<Five> rays;
    vector<int> number(size,-1);
    for(int key=1;key<size;key++){
        Five v{};int n=key;
        for(int j=0;j<5;j++){v[j]=n%p;n/=p;}
        if(*find_if(v.begin(),v.end(),[](int a){return a!=0;})!=1)continue;
        number[key]=rays.size();rays.push_back(v);
    }
    vector<Plane> catalog;
    catalog.reserve(5259970);
    array<int,14> S{},T{};
    for(int i=0;i<p;i++){S[i]=1;T[i]=i;} T[p]=1;

    for(int i=0;i<4;i++)for(int j=i+1;j<5;j++){
        Five A=zero,B=zero;A[i]=B[j]=1;
        vector<int*> free;
        for(int k=i+1;k<5;k++)if(k!=j)free.push_back(&A[k]);
        for(int k=j+1;k<5;k++)free.push_back(&B[k]);
        do{
            Plane plane{};
            for(int d=0;d<14;d++){
                int key=0;for(int k=4;k>=0;k--)key=p*key+mod(S[d]*A[k]+T[d]*B[k]);
                plane.ray[d]=number[key];
            }
            catalog.push_back(plane);
            unsigned h=0;while(h<free.size()&&++*free[h]==p){*free[h]=0;++h;}if(h==free.size())break;
        }while(true);
    }
    if(catalog.size()!=5259970 || rays.size()!=30941)return 2;
    Six P{};
    while(cin>>P[0]>>P[1]>>P[2]>>P[3]>>P[4]>>P[5]){
        int pivot=0;while(pivot<6&&!P[pivot])++pivot;
        if(pivot==6||P[pivot]!=1||F(P))return 2;
        array<int,5> idx{};for(int i=0,j=0;i<6;i++)if(i!=pivot)idx[j++]=i;
        // A smooth conic tangent at P is in the tangent hyperplane of X.
        // Differentiate F(P+k e_i) by coefficient extraction in F13.
        Five gradient{};
        for(int i=0;i<5;i++)for(int k=1;k<p;k++){
            Six shifted=P;shifted[idx[i]]=mod(shifted[idx[i]]+k);
            gradient[i]=mod(gradient[i]-inv[k]*F(shifted));
        }
        vector<unsigned> masks(rays.size());
        vector<uint8_t> admissible(rays.size()),linear(rays.size());
        for(unsigned j=0;j<rays.size();j++){
            Six v{};for(int i=0;i<5;i++)v[idx[i]]=rays[j][i];
            for(int k=0;k<p;k++){
                if(!F(v))masks[j]|=1U<<k;
                for(int i=0;i<6;i++)v[i]=mod(v[i]+P[i]);
            }
        }
        for(unsigned j=0;j<rays.size();j++){
            int a=0;for(int i=0;i<5;i++)a+=rays[j][i]*gradient[i];
            linear[j]=mod(a);
            admissible[j]=masks[j] || !linear[j];
        }
        int hits=0;
        for(const auto &plane:catalog){
            bool allowed=true;
            for(auto dir:plane.ray)if(!admissible[dir]){allowed=false;break;}
            if(!allowed)continue;
            unsigned roots[14];int missing=-1;bool viable=true;
            for(int d=0;d<14;d++){
                roots[d]=masks[plane.ray[d]];
                if(!roots[d]){if(missing>=0){viable=false;break;}missing=d;}
            }
            if(viable)for(int tangent=0;tangent<14;tangent++){
                if(linear[plane.ray[tangent]] || (missing>=0&&tangent!=missing))continue;
                int l=T[tangent],m=mod(-S[tangent]);
                vector<int> r;
                for(int d=0;d<14;d++)if(d!=tangent)r.push_back(d);
                stable_sort(r.begin(),r.end(),[&](int a,int b){return popcount(roots[a])<popcount(roots[b]);});
                int weights[14][3]{};
                for(int d=0;d<14;d++)for(int h=0;h<3;h++){
                    int k=r[(h+1)%3],j2=r[(h+2)%3],q=r[h];
                    auto det=[&](int a,int b){return mod(S[a]*T[b]-T[a]*S[b]);};
                    weights[d][h]=mod(-det(d,k)*det(d,j2)*inv[mod(det(q,k)*det(q,j2))]*(l*S[q]+m*T[q]));
                }
                for(unsigned a=roots[r[0]];a;a&=a-1)for(unsigned b=roots[r[1]];b;b&=b-1)for(unsigned c=roots[r[2]];c;c&=c-1){
                    int x=countr_zero(a),y=countr_zero(b),z=countr_zero(c);
                    auto q=[&](int d){return mod(weights[d][0]*x+weights[d][1]*y+weights[d][2]*z);};
                    if(!q(tangent))continue;
                    bool ok=true;
                    for(int d:r){int lambda=mod(-q(d)*inv[mod(l*S[d]+m*T[d])]);if(!(roots[d]&(1U<<lambda))){ok=false;break;}}
                    if(!ok)continue;
                    ++hits;
                    for(int v:P)cout<<v<<' ';
                    for(Five v:{rays[plane.ray[0]],rays[plane.ray[p]]}){Six w{};for(int k=0;k<5;k++)w[idx[k]]=v[k];for(int a:w)cout<<a<<' ';}
                    cout<<l<<' '<<m<<' '<<q(0)<<' '<<mod(q(1)-q(0)-q(p))<<' '<<q(p)<<'\n';
                }
            }
        }
        for(int v:P)cerr<<v<<' ';
        cerr<<hits<<'\n';
    }
}
