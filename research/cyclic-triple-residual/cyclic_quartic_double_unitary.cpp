// Marked quadratic pairs, all unitary changes of the four base rows.
// Run via cyclic_quartic_double_unitary.py, which supplies the dual matrix.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <vector>
using namespace std;

// Z[lambda]/(lambda^2-3) modulo 5 or 25.
template<int m> struct Ring {
    int a,b;
    Ring(int x=0,int y=0):a(x%m),b(y%m){}
    Ring operator+(Ring v)const{return {a+v.a,b+v.b};}
    Ring operator-(Ring v)const{return {a+m-v.a,b+m-v.b};}
    Ring operator*(Ring v)const{return {a*v.a+3*b*v.b,a*v.b+b*v.a};}
    Ring bar()const{return {a,m-b};}
    int code()const{return a+m*b;}
    bool operator==(Ring v)const{return code()==v.code();}
    bool operator!=(Ring v)const{return !(*this==v);}
};
using F=Ring<5>;
using L=Ring<25>;
L lift(F x){return {x.a,x.b};}
F divide(L x){assert(x.a%5==0 && x.b%5==0);return {x.a/5,x.b/5};}
F field(int i){return {i%5,i/5};}
template<class T> T cube(T x){return x*x*x;}

using V=array<F,4>;
F inner(const V &a,const V &b){
    F out=0;
    for(int i=0;i<4;i++)out=out+a[i].bar()*b[i];
    return out;
}
V combine(F x,const V &a,F y,const V &b){
    V out;
    for(int i=0;i<4;i++)out[i]=x*a[i]+y*b[i];
    return out;
}
V perp(const V &a,const V &b,const V &c){
    V d;
    for(int i=0;i<4;i++){
        int j=(i+1)%4,k=(i+2)%4,l=(i+3)%4;
        F det=a[j]*(b[k]*c[l]-b[l]*c[k])+a[k]*(b[l]*c[j]-b[j]*c[l])
              +a[l]*(b[j]*c[k]-b[k]*c[j]);
        d[i]=F(i%2?4:1)*det.bar();
    }
    assert(inner(d,a)==0 && inner(d,b)==0 && inner(d,c)==0);
    assert(inner(d,d)!=0);
    return d;
}

// Basis A, B, C, D in the four Fermat rows. The marked points are
// A +/- lambda*C and B +/- lambda*C. C and D have norm 3.
using Frame=array<V,4>;
Frame rows(const V &a,const V &b,const V &c,const V &d){
    Frame f;
    for(int i=0;i<4;i++)
        f[i]={a[i]+F(2)*b[i]+F(2)*d[i],F(3)*a[i]+F(3)*b[i]+d[i],
              F(4)*b[i]+d[i],c[i]};
    return f;
}

constexpr int n=16;
using Row=array<F,n>;
array<Row,5> obstruction;
struct Sample {
    L v,t,b,z,r;
    // Product in the quadratic algebra with generator squaring to the evaluated sextic Z.
    struct E { L x,y; };
    E mul(E a,E b)const{return {a.x*b.x+z*a.y*b.y,a.x*b.y+a.y*b.x};}
    E third(E a)const{return mul(mul(a,a),a);}
    F error(const Frame &f)const{
        E w[4],p[4];
        L odd=0;
        for(int i=0;i<4;i++){
            auto u=f[i];
            w[i]={lift(u[0])*v+lift(u[1])*t+lift(u[2])*b,lift(u[3])};
            p[i]=third(w[i]);
            odd=odd+mul(p[i],p[i]).y;
        }
        E xy=mul(w[2],w[3]);
        L mix=mul(mul(w[0],p[1]),xy).y+r*(mul(w[0],p[3]).y+mul(p[1],w[3]).y)+r*r*xy.y;
        return divide(L(7)*odd+L(5)*mix);
    }
};
array<Sample,n> samples;
L poly(initializer_list<int> coeff,L u){
    L h=0;
    for(auto it=coeff.end();it!=coeff.begin();)h=h*u+L(*--it);
    return h;
}
void prepare(){
    for(int i=0;i<n;i++){
        L u=lift(field(i));
        samples[i]={poly({1,2,3,1},u),poly({2,1,1,4},u),poly({1,2,3,2},u),
                    poly({4,0,3,0,3,0,3},u),poly({0,1,0,0,0,1},u)};
    }
    for(auto &w:obstruction)for(auto &e:w){int i;cin>>i;assert(cin);e=field(i);}
}
bool passes(const Frame &f){
    Row err;
    for(int i=0;i<n;i++)err[i]=samples[i].error(f);
    for(auto &w:obstruction){
        F sum=0;
        for(int i=0;i<n;i++)sum=sum+w[i]*err[i];
        if(sum!=0)return false;
    }
    return true;
}
int main(){
    prepare();
    vector<V> pts;
    for(int j=0;j<25*25*25*25;j++){
        V x;
        int h=j;
        for(F &a:x){a=field(h%25);h/=25;}
        if(inner(x,x)==1 && cube(x[1])+x[0]*x[2]*x[3]==0)pts.push_back(x);
    }
    map<int,vector<V>> groups;
    int ac=0;
    for(auto &p:pts)for(auto &q:pts)if(inner(p,q)==4){
        V a=combine(3,p,3,q);
        if(a==V{})continue;
        V c=combine(F(0,1),p,F(0,4),q);
        assert(inner(c,c)==3 && inner(a,a)==0 && inner(a,c)==0);
        int key=0;
        for(auto x:c)key=25*key+x.code();
        groups[key].push_back(a);
        ac++;
    }
    assert(pts.size()==3150 && ac==358992 && groups.size()==52344);
    cerr<<"points "<<pts.size()<<", AC "<<ac<<", C "<<groups.size()<<endl;
    int triples=0,count=0,ok=0,real=0,rok=0;
    for(auto &[key,v]:groups){
        V c;
        int h=key;
        for(int i=3;i>=0;i--){c[i]=field(h%25);h/=25;}
        for(auto &a:v)for(auto &b:v)if(inner(a,b)==1){
            triples++;
            V d0=perp(a,b,c);
            F norm=inner(d0,d0);
            for(int j=1;j<25;j++){
                F x=field(j);
                if(x*x.bar()*norm!=3)continue;
                V d=combine(x,d0,0,d0);
                auto f=rows(a,b,c,d);
                bool prime=true;
                for(auto r:f)for(auto y:r)if(y.b)prime=false;
                count++;
                real+=prime;
                if(passes(f)){
                    ok++;
                    rok+=prime;
                    for(auto r:f)for(auto y:r)cout<<y.code()<<' ';
                    cout<<'\n';
                }
            }
        }
    }
    assert(triples==379728 && count==6*triples && ok==144 && real==864 && rok==0);
    cerr<<"triples "<<triples<<", tested "<<count<<", pass "<<ok
        <<", prime field "<<real<<", pass "<<rok<<endl;
}
