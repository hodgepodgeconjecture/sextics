// First two coefficient tests for the genus-two chart with B1 nonzero.
// Run via cyclic_quartic_odd.py. All entries are in F_5.
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <algorithm>
using namespace std;
using F=array<int,19>;
F poly(int a){F f{};for(int i=0;a;a/=5,i++) f[i]=a%5;return f;}
int num(F f){int a=0;for(int i=8;i>=0;i--)a=a*5+f[i];return a;}
int deg(const F& a){for(int i=18;i>=0;i--)if(a[i])return i;return -1;}
bool sqfree(F a){
 // Degree five on s=1 gives a simple root at infinity.
 if(deg(a)<5)return false;
 F b{};
 for(int i=1;i<=6;i++)b[i-1]=a[i]*i%5;
 int x=deg(a),y=deg(b);
 while(y>0){
  for(int i=x-y;i>=0;i--){
   int c=a[y+i],d=b[y];
   for(int j=0;j<=y;j++)a[i+j]=(d*a[i+j]+5-c*b[j]%5)%5;
   for(int j=0;j<i;j++)a[j]=d*a[j]%5;
  }
  swap(a,b);x=y;y=deg(b);
 }
 return y==0;
}
F mul(const F&a,const F&b){
 F r{};int n=deg(a),m=deg(b);
 for(int i=0;i<=n;i++)for(int j=0;j<=m;j++)r[i+j]+=a[i]*b[j];
 for(int&x:r)x%=5;
 return r;
}
F add(const F&a,const F&b,int c=1){
 F r=a;for(int i=0;i<19;i++)r[i]=(r[i]+c*b[i])%5;return r;
}
using Mat=array<F,16>;
int piv[16];
int gauss(Mat&mat){
 int r=0; int inv[]={0,1,3,2,4};
 for(int j=0;j<17;j++){
  int q=r;while(q<16&&!mat[q][j])q++;
  if(q==16)continue;
  swap(mat[q],mat[r]);int u=inv[mat[r][j]];
  for(int i=j;i<18;i++)mat[r][i]=mat[r][i]*u%5;
  for(int i=0;i<16;i++)if(i!=r && mat[i][j]){
   int d=5-mat[i][j];
   for(int k=j;k<18;k++)mat[i][k]=(mat[i][k]+d*mat[r][k])%5;
  }
  piv[r++]=j;
 }
 for(int i=r;i<16;i++)if(mat[i][17])return -1;
 return r;
}
int main(){
 map<int,int> squares;
 for(int i=0;i<3125;i++)squares[num(mul(poly(i),poly(i)))]=i;
 int zt=0,rk[17]{},odd=0,ev=0,zero=0;
 F D{0,0,1,0,1};
 for(int j=1;j<78125;j++){
  auto z=poly(j);
  if(!sqfree(z))continue;
  zt++;
  auto z2=mul(z,z),z3=mul(z,z2);
  for(auto a:{1,5,6,11,16,21}){
   F l=poly(a),dl=mul(D,l),zl=mul(z,mul(l,l)),rhs=mul(dl,zl);
   // Unknowns are the two cross blocks (four each), followed
   // by the nine coefficients of the square of the quartic.
   Mat mat{};
   for(int i=0;i<4;i++){
    mat[5*i][i]=1;
    for(int k=0;k<13;k++)mat[k+i][4+i]=z2[k];
   }
   for(int i=0;i<9;i++)for(int k=0;k<8;k++)mat[k+i][8+i]=2*dl[k]%5;
   for(int i=0;i<16;i++)mat[i][17]=rhs[i];
   // The first eight columns are independent for squarefree Z.
   int r=gauss(mat);if(r<0)continue;
   assert(r>=13);
   for(int i=0;i<8;i++)assert(piv[i]==i);
   rk[r]++;
   int lim=1;for(int i=r;i<17;i++)lim*=5;
   for(int k=0;k<lim;k++){
    int val=k,h=0;F x{};
    for(int i=0;i<17;i++)if(h<r && piv[h]==i)h++;else{x[i]=val%5;val/=5;}
    for(int i=0;i<r;i++){
     int c=mat[i][17];
     for(int t=piv[i]+1;t<17;t++)c+=x[t]*(5-mat[i][t]);
     x[piv[i]]=c%5;
    }
    F w{};for(int i=0;i<9;i++)w[i]=x[i+8];
    auto it=squares.find(num(w)); if(it==squares.end())continue;
    odd++;
    auto B=poly(it->second);
    auto rem=mul(mul(D,B),add(w,zl,3));
    // A free coefficient (output -1) is handled over the
    // algebraic closure by the Python driver.
    int count=0,sol=0;
    for(int i=0;i<5;i++){
     auto s=add(rem,z3,5-i);
     if(!s[4]&&!s[9]&&!s[14]){count++;sol=i;}
    }
    if(!count)continue;
    ev++;zero+=it->second==0;
    cout<<j<<" "<<a<<" "<<it->second<<" "<<(count==1?sol:-1)<<" ";
    for(int t=0;t<8;t++)cout<<x[t]<<" ";
    cout<<"\n";
   }
  }
 }
 assert(zt==60000 && odd==5784 && ev==352 && zero==0);
 assert(rk[13]==576 && rk[14]==14928 && rk[15]==118432 && rk[16]==226064);
 cerr<<"Z "<<zt<<" odd "<<odd<<" ev "<<ev<<" zeroB "<<zero<<"\n";
 for(int i=0;i<17;i++)if(rk[i])cerr<<i<<":"<<rk[i]<<" ";
 cerr<<"\n";
}
