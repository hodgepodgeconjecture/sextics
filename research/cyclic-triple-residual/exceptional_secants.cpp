// Search the necessary ordinary-secant identities at good primes with rational vertex.
#include <array>
#include <iostream>
#include <vector>
#include <tuple>
#include <algorithm>
using namespace std;
int main(){
    long long candidates=0,primary=0,mixed=0,pure=0;
    int fields=0;
    for(int p=13;p<=997;p+=4){
        bool prime=true;for(int i=2;i*i<=p;i++)if(p%i==0)prime=false;
        if(!prime)continue;
        auto mod=[&](long long z){int v=z%p;return v<0?v+p:v;};
        vector<int> inv(p);inv[1]=1;
        for(int i=2;i<p;i++)inv[i]=mod(-1LL*(p/i)*inv[p%i]);
        int k=5*inv[7]%p;
        if(k==2||k==p-2)continue;
        ++fields;
        vector<array<int,7>> pow(p);
        for(int i=0;i<p;i++){pow[i][0]=1;for(int j=1;j<=6;j++)pow[i][j]=pow[i][j-1]*i%p;}
        vector<vector<int>> roots(p);
        for(int i=0;i<p;i++)roots[pow[i][6]].push_back(i);
        vector<pair<int,int>> end;
        for(int x=0;x<p;x++)for(int b:roots[mod(-1-pow[x][6]-k*pow[x][3])])end.emplace_back(x,b);
        for(size_t i=0;i<end.size();i++)for(size_t j=0;j<i;j++){
            auto [x,b]=end[i];auto [y,c]=end[j];int diff=mod(x-y);
            if(!diff)continue;
            int f=mod(1+pow[x][3]),g=mod(1+pow[y][3]);
            if(!f||!g||f==g)continue;
            int v=mod((b-c)*inv[diff]);
            auto hv=[&](int x,int b,int delta){
                int h=mod(1LL*inv[delta]*mod(6*pow[x][5]+3*k*pow[x][2]+6*v*pow[b][5]));
                int hp=mod(1LL*inv[delta]*mod(15*pow[x][4]+3*k*x+15LL*v*v*pow[b][4]-h));
                return pair<int,int>{h,hp};
            };
            auto [h,hp]=hv(x,b,diff);auto [l,lp]=hv(y,c,p-diff);
            if(!h||!l)continue;
            ++candidates;
            int A=h*inv[f]%p,B=l*inv[g]%p,C=mod((A-B)*inv[diff]);
            if(mod(3*pow[x][2]*A+f*C-hp)||mod(3*pow[y][2]*B+g*C-lp))continue;
            ++primary;
            // Given a polynomial N, M=(N-hL)/q, L=N/h modulo q.
            // Test M/f1 at the two endpoints, allowing a second-order a_z correction.
            auto compatible=[&](int N1,int N2,int d1,int d2){
                int L1=N1*inv[h]%p,L2=N2*inv[l]%p,slope=mod((L1-L2)*inv[diff]);
                int first=mod(d1-hp*L1-h*slope);
                int second=mod(d2-lp*L2-l*slope);
                return mod(first*g+second*f)==0;
            };
            bool cross=compatible(6*pow[b][5]%p,6*pow[c][5]%p,mod(30LL*v*pow[b][4]),mod(30LL*v*pow[c][4]));
            if(cross)++mixed;
            bool diagonal=compatible(mod(pow[b][2]*A),mod(pow[c][2]*B),mod(2LL*b*v*A+pow[b][2]*C),
                                     mod(2LL*c*v*B+pow[c][2]*C));
            if(cross&&diagonal)++pure;
            cout<<p<<' '<<x<<' '<<b<<' '<<y<<' '<<c<<' '<<cross<<' '<<diagonal<<'\n';
        }
    }
    cerr<<fields<<" fields; "<<candidates<<" ordinary target-sensitive pairs; "<<primary
        <<" primary exceptions; "<<mixed<<" pass mixed test; "<<pure<<" pass both cubic-degree tests\n";
}
