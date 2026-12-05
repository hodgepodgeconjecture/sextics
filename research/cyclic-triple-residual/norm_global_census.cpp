// Exhaustive rational-point discovery over F_13 only; not a characteristic-zero proof.
// Coordinates are (X0,X1,Y0,Y1,Y2); the norm point also records a binary quadratic.
// Run: g++ -O3 -std=c++17 norm_global_census.cpp -o /tmp/norm-global-census
//      /tmp/norm-global-census > norm-global-census.json
#include <array>
#include <vector>
#include <unordered_map>
#include <map>
#include <string>
#include <iostream>
#include <functional>
#include <tuple>
using namespace std;
constexpr int P=13, K=10;
using Poly=array<int,7>;
using Line=array<array<int,2>,5>;
using Exp=array<int,5>;
int mod(int x){x%=P;return x<0?x+P:x;}
int power(int x,int n){int y=1;while(n){if(n&1)y=y*x%P;x=x*x%P;n>>=1;}return y;}
Poly powtab[P][P][7];
Poly mul(Poly a,Poly b){Poly c{};for(int i=0;i<7;i++)for(int j=0;j+i<7;j++)c[i+j]=(c[i+j]+a[i]*b[j])%P;return c;}
vector<pair<int,Exp>> terms={{1,{6,0,0,0,0}},{1,{0,6,0,0,0}},{1,{0,0,6,0,0}},{1,{0,0,0,6,0}},{1,{0,0,0,0,6}},{K,{3,1,1,1,0}},{K,{2,0,1,1,2}},{K,{1,1,0,3,1}}};
vector<pair<int,Exp>> bt={{K,{3,0,0,0,0}},{K,{1,0,0,1,1}},{K,{0,1,1,1,0}}};
Poly restrict_poly(const Line& L,const vector<pair<int,Exp>>& ts,int deriv=-1){
 Poly out{};
 for(auto [co,ex]:ts){if(deriv>=0){co*=ex[deriv];if(!co)continue;ex[deriv]--;}
  Poly f{};f[0]=mod(co);
  for(int i=0;i<5;i++)if(ex[i])f=mul(f,powtab[L[i][0]][L[i][1]][ex[i]]);
  for(int i=0;i<7;i++)out[i]=(out[i]+f[i])%P;
 }return out;
}
unsigned key(const Poly&a){unsigned n=0;for(int i=6;i>=0;i--)n=n*P+a[i];return n;}
int rankmat(vector<vector<int>> a){int n=a.size(),m=a[0].size(),row=0;
 for(int col=0;col<m&&row<n;col++){
  int k=row;while(k<n&&!a[k][col])k++;if(k==n)continue;swap(a[k],a[row]);
  int z=power(a[row][col],P-2);for(int j=col;j<m;j++)a[row][j]=a[row][j]*z%P;
  for(int i=row+1;i<n;i++){int c=a[i][col];for(int j=col;j<m;j++)a[i][j]=mod(a[i][j]-c*a[row][j]);}row++;
 }return row;
}
int eval(const Poly&a,int s,int t,int deg){int v=0;for(int i=0;i<=deg;i++)v=(v+a[i]*power(s,deg-i)*power(t,i))%P;return v;}
int der(const Poly&a,int s,int t,int deg,bool by_t){int v=0;for(int i=0;i<=deg;i++){int n=by_t?i:deg-i;if(n)v=(v+a[i]*n*power(s,deg-i-(by_t?0:1))*power(t,i-(by_t?1:0)))%P;}return v;}
void emitline(const Line& L){cout<<'[';for(int i=0;i<5;i++){if(i)cout<<',';cout<<'['<<L[i][0]<<','<<L[i][1]<<']';}cout<<']';}
int main(){
 for(int a=0;a<P;a++)for(int b=0;b<P;b++){powtab[a][b][0][0]=1;Poly l{};l[0]=a;l[1]=b;for(int n=1;n<=6;n++)powtab[a][b][n]=mul(powtab[a][b][n-1],l);}
 unordered_map<unsigned,vector<array<int,3>>> cubes;
 for(int a=0;a<P;a++)for(int b=0;b<P;b++)for(int c=0;c<P;c++){Poly u{};u[0]=a;u[1]=b;u[2]=c;cubes[key(mul(mul(u,u),u))].push_back({a,b,c});}
 long long total=0,norms=0;map<string,long long> counts;map<string,pair<Line,array<int,3>>> reps;map<string,long long> exchange;map<string,tuple<Line,array<int,3>,int,int,int>> exreps;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
  Line L{};L[i]={1,0};L[j]={0,1};vector<pair<int,int>> free;
  for(int c=i+1;c<5;c++)if(c!=j){free.push_back({c,0});if(c>j)free.push_back({c,1});}
  function<void(int)> scan=[&](int f){if(f<(int)free.size()){auto [c,h]=free[f];for(int v=0;v<P;v++){L[c][h]=v;scan(f+1);}return;}
   total++;Poly C=restrict_poly(L,terms);auto found=cubes.find(key(C));if(found==cubes.end())return;
   vector<int> normal;for(int c=0;c<5;c++)if(c!=i&&c!=j)normal.push_back(c);
   vector<vector<int>> J(7,vector<int>(9));
   for(int h=0;h<3;h++){Poly g=restrict_poly(L,terms,normal[h]);for(int a=0;a<7;a++){J[a][2*h]=g[a];J[a][2*h+1]=a?g[a-1]:0;}}
   Poly beta=restrict_poly(L,bt);array<Poly,3> bgrad;for(int h=0;h<3;h++)bgrad[h]=restrict_poly(L,bt,normal[h]);
   for(auto uv:found->second){norms++;Poly u{};for(int a=0;a<3;a++)u[a]=uv[a];Poly u2=mul(u,u);
    for(int a=0;a<7;a++)for(int b=0;b<3;b++)J[a][6+b]=a>=b?mod(-3*u2[a-b]):0;
    int rank=rankmat(J);string typ=uv==array<int,3>{0,0,0}?"zero":(mod(uv[1]*uv[1]-4*uv[0]*uv[2])==0?"square":"distinct");
    string loc=(L[0]==array<int,2>{0,0}?"X0":(L[3]==array<int,2>{0,0}?"a0":"off"));
    string label=loc+"/"+typ+"/rank"+to_string(rank);counts[label]++;if(!reps.count(label))reps[label]={L,uv};
    if(rank==7)for(int t=0;t<=P;t++){int ss=t==P?0:1,tt=t==P?1:t;int uu=eval(u,ss,tt,2),bb=eval(beta,ss,tt,3);
     for(int z=0;z<P;z++)if(mod(z*z*z-3*uu*z+bb)==0&&mod(z*z-uu)==0&&mod(der(beta,ss,tt,3,t!=P)-3*z*der(u,ss,tt,2,t!=P))==0){
      vector<int> last(9);for(int h=0;h<3;h++){int val=eval(bgrad[h],ss,tt,2);last[2*h]=val*ss%P;last[2*h+1]=val*tt%P;}
      last[6]=mod(-3*z*ss*ss);last[7]=mod(-3*z*ss*tt);last[8]=mod(-3*z*tt*tt);auto JJ=J;JJ.push_back(last);
      string flag=label+(rankmat(JJ)==7?"/ambient-singular":"/fiber-only");exchange[flag]++;if(!exreps.count(flag))exreps[flag]={L,uv,ss,tt,z};
     }
    }
   }
  };scan(0);
  cerr<<"cell "<<i<<j<<" lines="<<total<<" norm="<<norms<<"\n";
 }
 cout<<"{\"prime\":"<<P<<",\"grassmannian_lines\":"<<total<<",\"norm_points\":"<<norms<<",\"strata\":[";
 bool first=true;for(auto [lab,n]:counts){if(!first)cout<<',';first=false;cout<<"{\"label\":\""<<lab<<"\",\"count\":"<<n<<",\"line\":";emitline(reps[lab].first);auto u=reps[lab].second;cout<<",\"u\":["<<u[0]<<','<<u[1]<<','<<u[2]<<"]}";}
 cout<<"],\"exchange\":[";first=true;for(auto [lab,n]:exchange){if(!first)cout<<',';first=false;cout<<"{\"label\":\""<<lab<<"\",\"count\":"<<n<<",\"line\":";auto [ell,uv,ss,tt,z]=exreps[lab];emitline(ell);cout<<",\"u\":["<<uv[0]<<','<<uv[1]<<','<<uv[2]<<"],\"S\":"<<ss<<",\"T\":"<<tt<<",\"z\":"<<z<<'}';}cout<<"]}\n";
}
