// Lines over F_169 through F_13 points, emitted once per conjugate pair.
// Element a+bu (u^2=2) has index a+13b.
#include <array>
#include <algorithm>
#include <iostream>
#include <vector>
using namespace std;
constexpr int p=13,q=169;
using Six=array<int,6>;
using Four=array<int,4>;
int addt[q][q],mul[q][q],negateF[q],inv[q],root[q],cube[q],sixth[q];
int add(int a,int b){return addt[a][b];}
int times(int a,int b){return mul[a][b];}
int sub(int a,int b){return add(a,negateF[b]);}
int F(const Six& v){
    auto [X,x,w,y,a,b]=v;
    int res=0;for(int j:v)res=add(res,sixth[j]);
    int mix=times(cube[X],add(times(x,times(y,a)),cube[w]));
    mix=add(mix,times(times(X,X),times(times(y,a),times(b,b))));
    mix=add(mix,times(times(X,x),times(cube[a],b)));
    mix=add(mix,times(cube[w],times(a,add(times(X,b),times(x,y)))));
    return add(res,times(10,mix));
}
int taylor(Six P,Six V,int deg){
    // Coefficient of k^deg via summation over k in F13*, 1<=deg<=2.
    int val=0;
    for(int k=1;k<p;k++){Six x;for(int i=0;i<6;i++)x[i]=add(P[i],times(k,V[i]));
        val=sub(val,times(F(x),deg==1?inv[k]:times(inv[k],inv[k])));}
    return val;
}
int main(){
    fill(root,root+q,-1);
    for(int a=0;a<q;a++)for(int b=0;b<q;b++){
        addt[a][b]=(a%p+b%p)%p+p*((a/p+b/p)%p);
        mul[a][b]=(a%p*(b%p)+2*(a/p)*(b/p))%p+p*((a%p*(b/p)+a/p*(b%p))%p);
        if(mul[a][b]==1)inv[a]=b;
        if(addt[a][b]==0)negateF[a]=b;
    }
    for(int a=0;a<q;a++){root[times(a,a)]=a;cube[a]=times(a,times(a,a));sixth[a]=times(cube[a],cube[a]);}
    Six P{};
    while(cin>>P[0]>>P[1]>>P[2]>>P[3]>>P[4]>>P[5]){
        int pivot=0;while(pivot<6&&!P[pivot])++pivot;
        if(pivot==6||P[pivot]!=1||F(P))return 2;
        Six g{};int h=-1;
        for(int i=0;i<6;i++)if(i!=pivot){Six e{};e[i]=1;g[i]=taylor(P,e,1);if(g[i])h=i;}
        if(h<0)return 3;
        array<int,4> free{};array<Six,4> E{};int f=0;
        for(int i=0;i<6;i++)if(i!=pivot&&i!=h){
            free[f]=i;E[f][i]=1;E[f][h]=sub(0,times(g[i],inv[g[h]]));++f;
        }
        int Q[4][4]{};
        for(int i=0;i<4;i++)Q[i][i]=taylor(P,E[i],2);
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
            Six e;for(int n=0;n<6;n++)e[n]=add(E[i][n],E[j][n]);
            Q[i][j]=sub(taylor(P,e,2),add(Q[i][i],Q[j][j]));
        }
        int paircount=0,rational=0;
        for(int chart=0;chart<4;chart++){
            Four d{};d[chart]=1;
            do{
                int c=0,b=0,a=Q[3][3];
                for(int i=chart;i<3;i++){
                    b=add(b,times(d[i],Q[i][3]));
                    for(int j=i;j<3;j++)c=add(c,times(Q[i][j],times(d[i],d[j])));
                }
                auto test=[&](int last){
                    d[3]=last;Six v{};
                    for(int i=0;i<4;i++){v[free[i]]=d[i];v[h]=add(v[h],times(d[i],E[i][h]));}
                    for(int k=0;k<4;k++){Six x;for(int i=0;i<6;i++)x[i]=add(v[i],times(k,P[i]));
                        if(F(x))return;}
                    // Rational direction frame has a normalized pivot, so Frobenius acts coefficientwise.
                    auto first=find_if(d.begin(),d.end(),[](int z){return z>=p;});
                    if(first==d.end()){++rational;return;}
                    if(*first/p>6)return;
                    ++paircount;for(int z:P)cout<<z<<' ';
                    for(int z:v)cout<<z%p<<' ';
                    for(int z:v)cout<<z/p<<' ';
                    cout<<'\n';
                };
                if(chart==3){if(!a)test(1);}
                else if(a){int disc=sub(times(b,b),times(4,times(a,c)));int s=root[disc];
                    if(s>=0){int fac=inv[times(2,a)];test(times(sub(s,b),fac));
                        if(s)test(times(sub(negateF[s],b),fac));}}
                else if(b)test(times(negateF[c],inv[b]));
                else if(!c)for(int j=0;j<q;j++)test(j);
                int j=2;while(j>chart && ++d[j]==q){d[j]=0;--j;}
                if(j<=chart)break;
            }while(true);
        }
        for(int z:P)cerr<<z<<' ';cerr<<rational<<' '<<paircount<<'\n';
    }
}
