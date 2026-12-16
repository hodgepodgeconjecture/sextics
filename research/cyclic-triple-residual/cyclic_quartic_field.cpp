// Enumerate B and Z over F_25. See cyclic-quartic-field.md.
// The hash only selects a bucket. Compare all 22 remaining evaluations.
#include <array>
#include <vector>
#include <cassert>
#include <cstdio>
using namespace std;
constexpr int N=26, K=19, L=1048576;
using V=array<int,N>;
int Add[25][25],Mul[25][25],Inv[25],C[25],Zim[25],Dim[N][25],D[N];
V bas[7][25];
using R=array<unsigned char,N>;
struct Entry {R code;int prev,b;};
vector<Entry> table;
int head[L];
vector<int> roots,axes;
int power(int x,int n){
    int u=1;
    while(n--)u=Mul[u][x];
    return u;
}
void init(){
    for(int i=0;i<25;i++)for(int j=0;j<25;j++){
        int a=i%5,b=i/5,c=j%5,d=j/5;
        Add[i][j]=(a+c)%5+5*((b+d)%5);
        Mul[i][j]=(a*c+3*b*d)%5+5*((a*d+b*c)%5);
        if(Mul[i][j]==1)Inv[i]=j;
    }
    for(int x=0;x<25;x++){
        C[x]=power(x,3);
        Zim[x]=Mul[3][C[x]]/5;
        if(!Zim[x])axes.push_back(x);
        if(C[x]==1)roots.push_back(x);
    }
    assert(roots.size()==3 && axes.size()==13);
    for(int x=0;x<25;x++){
        int y=power(x,2);
        D[x]=Mul[y][Add[1][y]];
        for(int v=0;v<25;v++)Dim[x][v]=Mul[D[x]][C[v]]/5;
    }
    // Lagrange basis evaluated at the 26 points, infinity last.
    int sel[7]={0,2,3,25,1,4,5};
    for(int i=0;i<7;i++)for(int x=0;x<26;x++){
        int y=1;
        for(int j=0;j<7;j++)if(j!=i){
            int u=sel[j];
            int z=u==25?x!=25:x==25?1:Add[x][Mul[4][u]];
            y=Mul[y][z];
        }
        bas[i][1][x]=y;
    }
    for(int i=0;i<7;i++){
        int k=Inv[bas[i][1][sel[i]]];
        assert(k);
        for(int x=0;x<N;x++){
            int u=Mul[k][bas[i][1][x]];
            for(int y=0;y<25;y++)bas[i][y][x]=Mul[y][u];
        }
    }
}
constexpr int pts[22]={1,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24};
// Fix the square class of the first nonzero coefficient of B.
void index_all(){
    for(int code=1;code<9765625;code++){
        int q=code;
        while(q%25==0)q/=25;
        if(q%25!=1&&q%25!=5)continue;
        int a[5];q=code;
        for(auto &x:a){x=q%25;q/=25;}
        Entry e{};
        e.b=code;
        int key=0;
        for(int i=0;i<22;i++){
            int x=pts[i],v=0;
            for(int j=4;j>=0;j--)v=Add[Mul[x][v]][a[j]];
            e.code[i]=Dim[x][v];
            if(i<K)key=(5*key+e.code[i])%L;
        }
        e.prev=head[key];table.push_back(e);head[key]=table.size();
    }
    fprintf(stderr,"b %zu\n",table.size());
}
long long count=0,hits=0;
// Choose the least possible first nonzero evaluation of Z modulo mu_3.
void run(const V& cur,int level,bool fixed){
    if(level<6){
        for(int i=0;i<(level<4?13:25);i++){
            int j=level<4?axes[i]:i;
            if(!fixed&&(Mul[roots[1]][j]<j||Mul[roots[2]][j]<j))continue;
            V next;
            for(int h=0;h<N;h++)next[h]=Add[cur[h]][bas[level][j][h]];
            run(next,level+1,fixed||j);
        }
        return;
    }
    for(int w=0;w<25;w++){
        if(!fixed&&(!w||Mul[roots[1]][w]<w||Mul[roots[2]][w]<w))continue;
        count++;
        int key=0;
        for(int i=0;i<K;i++){
            int j=pts[i];
            key=(5*key+Zim[Add[cur[j]][bas[6][w][j]]])%L;
        }
        for(int m=head[key];m;m=table[m-1].prev){
            auto &e=table[m-1];
            int i=0;
            for(;i<22;i++){
                int j=pts[i];
                if(Zim[Add[cur[j]][bas[6][w][j]]]!=e.code[i])break;
            }
            if(i==22){
                hits++;
                printf("%d",e.b);
                for(int j:{0,1,2,3,4,5,25})printf(" %d",Add[cur[j]][bas[6][w][j]]);
                puts("");
            }
        }
    }
}
int main(){
    init();
    index_all();
    run(V{},0,false);
    fprintf(stderr,"count %lld hits %lld\n",count,hits);
}
