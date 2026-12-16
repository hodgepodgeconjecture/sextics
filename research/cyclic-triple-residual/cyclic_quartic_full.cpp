// Full-rank double covers with even B. Run via cyclic_quartic_full.py.
// All field elements are coded by a+5b for a+b*lambda, lambda^2=3.
// The columns m[0],...,m[3] are the odd vector and the three even vectors.
// The driver supplies their Gram data and a coefficient matrix for the cubics.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>
using namespace std;

using F=int;
using Vec=array<F,4>;
using Mat=array<Vec,4>;
int plus25[25][25],mul25[25][25],neg25[25],inv25[25],bar25[25],cube25[25];
inline F add(F x,F y){return plus25[x][y];}
inline F sub(F x,F y){return plus25[x][neg25[y]];}
inline F mul(F x,F y){return mul25[x][y];}
template<class... A> F mul(F x,F y,A... a){return mul(mul(x,y),a...);}
template<class... A> F add(F x,F y,A... a){return add(add(x,y),a...);}
F dot(const Vec &x,const Vec &y){
    F t=0;
    for(int k=0;k<4;k++)t=add(t,mul(bar25[x[k]],y[k]));
    return t;
}
vector<Vec> phases;
void field(){
    for(int i=0;i<25;i++)for(int j=0;j<25;j++){
        int x=i%5,y=i/5,r=j%5,s=j/5;
        plus25[i][j]=(x+r)%5+5*((y+s)%5);
        mul25[i][j]=(x*r+3*y*s)%5+5*((x*s+y*r)%5);
        if(mul25[i][j]==1)inv25[i]=j;
        if(plus25[i][j]==0)neg25[i]=j;
        bar25[i]=x+5*((5-y)%5);
    }
    vector<F> units;
    for(F x=0;x<25;x++){
        cube25[x]=mul(x,x,x);
        if(mul(x,bar25[x])==1)units.push_back(x);
    }
    // All diagonal phases preserving ell up to scale. Keeping c canonical
    // will leave a small stabilizer, removed using the rest of the frame.
    for(F v:units)for(F t:units)for(F x:units)
        phases.push_back({v,t,x,mul(cube25[t],inv25[v],inv25[x])});
    assert(phases.size()==216);
}

int markedCount;
bool lowerRank=false;
F z[7],big[5],g[3][3],basis[3][4],dual[5][16],motion[2][4][4];
int zmarks[2];
F secondRatio=1;
void input(){
    cin>>markedCount;
    for(auto &i:z)cin>>i;
    for(auto &i:big)cin>>i;
    for(auto &v:g)for(auto &i:v)cin>>i;
    for(auto &v:basis)for(auto &i:v)cin>>i;
    for(auto &v:dual)for(auto &i:v)cin>>i;
    for(auto &m:motion)for(auto &v:m)for(auto &i:v)cin>>i;
    assert(cin && (markedCount==1 || markedCount==2));
    for(int j=0;j<2;j++){
        zmarks[j]=0;
        for(int k=6;k>=0;k--)zmarks[j]=add(z[k],mul(j?4:1,zmarks[j]));
    }
    if(!lowerRank && markedCount==1){
        // Two proportional nonzero marks, possibly with different Z values.
        for(int i=0;i<3;i++){
            F first=0,second=0;
            for(int j=3;j>=0;j--){
                first=add(basis[i][j],first);
                second=add(basis[i][j],mul(4,second));
            }
            assert(first==(i==0));
            if(i==0)secondRatio=second;
            else assert(second==0);
        }
        assert(secondRatio);
    }
    if(lowerRank){
        // The last vector now completes the frame but has zero cubic.
        // The four test rows are followed by one zero padding row.
        for(F x:basis[2])assert(x==0);
        for(F x:dual[4])assert(x==0);
    }
}

// Enumerate the affine linear solutions <w_i,x> = rhs_i.
struct Affine {
    int n;
    int pivot[4]{},freecol[4]{};
    Mat r{};
    Vec d{};
    Affine(int m,const Mat& w,const Vec& rhs):n(m),d(rhs){
        for(int i=0;i<n;i++)for(int j=0;j<4;j++)r[i][j]=bar25[w[i][j]];
        int k=0,f=0;
        for(int j=0;j<4;j++){
            int a=k;
            while(a<n&&!r[a][j])a++;
            if(a==n){freecol[f++]=j;continue;}
            swap(r[a],r[k]);swap(d[a],d[k]);
            F u=inv25[r[k][j]];
            for(auto& x:r[k])x=mul(x,u);
            d[k]=mul(d[k],u);
            for(int b=0;b<n;b++)if(b!=k&&r[b][j]){
                F v=r[b][j];
                for(int c=0;c<4;c++)r[b][c]=sub(r[b][c],mul(v,r[k][c]));
                d[b]=sub(d[b],mul(v,d[k]));
            }
            pivot[k++]=j;
        }
        assert(k==n);
    }
    template<class T> void each(T fn)const{
        int size=1;
        for(int j=n;j<4;j++)size*=25;
        Vec x{};
        for(int i=0;i<size;i++){
            int q=i;
            for(int j=0;j<4-n;j++){x[freecol[j]]=q%25;q/=25;}
            for(int j=0;j<n;j++){
                F y=d[j];
                for(int a=0;a<4-n;a++){
                    int b=freecol[a];
                    y=sub(y,mul(r[j][b],x[b]));
                }
                x[pivot[j]]=y;
            }
            fn(x);
        }
    }
};

// Arithmetic at z_real^2=Z, encoded by the even and odd coefficients.
struct Pair {F a,b;};
inline Pair psum(Pair x,Pair y){return {add(x.a,y.a),add(x.b,y.b)};}
inline Pair times(Pair x,Pair y,F Z){
    return {add(mul(x.a,y.a),mul(x.b,y.b,Z)),add(mul(x.a,y.b),mul(x.b,y.a))};
}
inline Pair third(Pair x,F Z){return times(times(x,x,Z),x,Z);}
inline Pair mark(const Vec&a,const Vec&c,F Z){
    return psum(third({a[1],c[1]},Z),times({a[0],c[0]},times({a[2],c[2]},{a[3],c[3]},Z),Z));
}

// Differential of both coefficients of ell at each mark on the four
// even motions after scaling. Used for reporting, never as a filter.
int tangent(const Mat& m){
    Mat jac{};
    for(int l=0;l<2;l++){
        F Z=zmarks[l];
        auto a=m[l==1&&markedCount==2?2:1];
        if(l==1 && markedCount==1)for(auto &v:a)v=mul(v,secondRatio);
        const auto &c=m[0];
        Pair x[4],grad[4];
        for(int i=0;i<4;i++)x[i]={a[i],c[i]};
        grad[0]=times(x[2],x[3],Z);
        grad[1]=times(Pair{3,0},times(x[1],x[1],Z),Z);
        grad[2]=times(x[0],x[3],Z);
        grad[3]=times(x[0],x[2],Z);
        Pair dz{add(mul(3,a[1],c[1],c[1]),mul(a[0],c[2],c[3]),
                    mul(c[0],a[2],c[3]),mul(c[0],c[2],a[3])),
                add(cube25[c[1]],mul(c[0],c[2],c[3]))};
        for(int k=0;k<4;k++){
            auto &s=motion[l][k];
            F even=mul(s[3],dz.a),odd=mul(s[3],dz.b);
            for(int i=0;i<4;i++){
                F t=add(mul(s[0],m[1][i]),mul(s[1],m[2][i]),mul(s[2],m[3][i]));
                even=add(even,mul(grad[i].a,t));
                odd=add(odd,mul(grad[i].b,t));
            }
            jac[2*l][k]=even;jac[2*l+1][k]=odd;
        }
    }
    int r=0;
    for(int j=0;j<4;j++){
        int k=r;
        while(k<4&&!jac[k][j])k++;
        if(k==4)continue;
        swap(jac[k],jac[r]);
        for(int i=r+1;i<4;i++){
            F u=mul(jac[i][j],inv25[jac[r][j]]);
            for(int t=j;t<4;t++)jac[i][t]=sub(jac[i][t],mul(u,jac[r][t]));
        }
        r++;
    }
    return r;
}

// Lift a + lambda*b to (Z/25)[lambda]/(lambda^2-3).
struct Lift {
    int a,b;
    Lift(int x=0,int y=0):a(x%25),b(y%25){}
    Lift operator+(Lift z)const{return {a+z.a,b+z.b};}
    Lift operator*(Lift z)const{return {a*z.a+3*b*z.b,a*z.b+b*z.a};}
    F code()const{return a%5+5*(b%5);}
    F divide()const{assert(code()==0);return a/5+5*(b/5);}
};
Lift up(F x){return {x%5,x/5};}
struct Point {
    Lift p[3],Z;
    F R;
    void init(F t){
        for(int i=0;i<3;i++)for(int j=3;j>=0;j--)p[i]=p[i]*up(t)+up(basis[i][j]);
        for(int j=6;j>=0;j--)Z=Z*up(t)+up(z[j]);
        R=0;
        for(int j=4;j>=0;j--)R=add(mul(t,R),big[j]);
        R=mul(R,t);
    }
    Vec error(const Mat& m)const{
        Pair x[4];
        Lift odd;
        for(int i=0;i<4;i++){
            Lift a=p[0]*up(m[1][i])+p[1]*up(m[2][i])+p[2]*up(m[3][i]);
            F c=m[0][i];
            x[i]={a.code(),c};
            // [z] (a+c z)^6 = ac(6 a^4 + 20 a^2 c^2 Z + 6 c^4 Z^2)
            Lift b=up(c),u=a*a,v=b*b*Z;
            odd=odd+a*b*(Lift(6)*(u*u+v*v)+Lift(20)*u*v);
        }
        F w=Z.code();
        Pair xy=times(x[2],x[3],w),t=third(x[1],w);
        return {add(mul(2,odd.divide()),times(times(x[0],t,w),xy,w).b),
                mul(R,times(x[0],third(x[3],w),w).b),mul(R,times(t,x[3],w).b),
                mul(R,R,xy.b)};
    }
} points[16];

long long countRank[5]{},survive[5]{};
int cs=0;
void visit(const Mat& m,const vector<Vec>& stabilizer){
    for(auto &s:stabilizer){
        bool stop=false;
        for(int i=1;i<(lowerRank?3:4)&&!stop;i++)for(int j=0;j<4;j++){
            int v=mul(m[i][j],s[j]);
            if(v<m[i][j])return;
            if(v>m[i][j]){stop=true;break;}
        }
    }
    // The projected error is the first column plus three columns scaled
    // by a, b, b^3/a. All 36 choices occur under the diagonal phases.
    int r=lowerRank?0:tangent(m);
    countRank[r]++;
    Vec sum[5]{};
    for(int j=0;j<16;j++){
        auto err=points[j].error(m);
        for(int i=0;i<5;i++)for(int k=0;k<4;k++)
            sum[i][k]=add(sum[i][k],mul(dual[i][j],err[k]));
    }
    for(F a=1;a<25;a++)if(mul(a,bar25[a])==1)
        for(F b=1;b<25;b++)if(mul(b,bar25[b])==1){
            F c=mul(cube25[b],inv25[a]);
            bool ok=true;
            for(auto &s:sum)if(add(s[0],mul(a,s[1]),mul(b,s[2]),mul(c,s[3]))){ok=false;break;}
            if(ok){
                survive[r]++;
                cout<<r<<" "<<a<<" "<<b;
                for(auto &t:m)for(int e:t)cout<<" "<<e;
                cout<<"\n";
            }
        }
}

void solve(const Vec& c,const vector<Vec>& stabilizer){
    // In the lower-rank one-vector case the second mark has zero
    // even vector, so ell(c) must vanish since Z_- is a unit.
    if(lowerRank && markedCount==1 && add(cube25[c[1]],mul(c[0],c[2],c[3])))return;
    Mat m{c};
    vector<Vec> choices[2];
    Affine(1,m,Vec{}).each([&](const Vec &a){
        F d=dot(a,a);
        for(int i=0;i<markedCount;i++)if(d==g[i][i]&&a!=Vec{}){
            Pair h=mark(a,c,zmarks[i]);
            if(!h.a&&!h.b)choices[i].push_back(a);
        }
    });
    for(auto &a:choices[0]){
        if(!lowerRank && markedCount==1){
            Vec b=a;
            for(auto &v:b)v=mul(v,secondRatio);
            Pair h=mark(b,c,zmarks[1]);
            if(h.a||h.b)continue;
        }
        m[1]=a;
        auto next=[&](const Vec&b){
            if(dot(a,b)!=g[0][1]||dot(b,b)!=g[1][1])return;
            // Two prescribed images must be independent, even when their
            // two-by-two Gram matrix is singular.
            int i=0;while(i<4&&!a[i])i++;
            assert(i<4);
            bool indep=false;
            for(int j=0;j<4;j++)if(mul(a[i],b[j])!=mul(b[i],a[j]))indep=true;
            if(!indep)return;
            m[2]=b;
            bool completed=false;
            Affine(3,m,{0,g[0][2],g[1][2],0}).each([&](const Vec& d){
                if(lowerRank && completed)return;
                if(dot(d,d)==g[2][2]){m[3]=d;visit(m,stabilizer);completed=true;}
            });
            assert(completed);
        };
        if(markedCount==2)for(auto &b:choices[1])next(b);
        else Affine(2,m,{0,g[0][1],0,0}).each(next);
    }
}
int main(int argc,char** argv){
    lowerRank=argc==2 && string(argv[1])=="--rank-three";
    assert(argc==1 || lowerRank);
    field();input();
    assert(!lowerRank || markedCount==2 || zmarks[1]!=0);
    // Sixteen distinct arguments determine a degree-fifteen form.
    for(int j=0;j<16;j++)points[j].init(j);
    for(int i=0;i<25*25*25*25;i++){
        Vec c;int q=i;
        for(auto &x:c){x=q%25;q/=25;}
        if(dot(c,c)!=3)continue;
        vector<Vec> st;
        bool best=true;
        for(auto &s:phases){
            Vec d;
            for(int j=0;j<4;j++)d[j]=mul(s[j],c[j]);
            if(d<c){best=false;break;}
            if(d==c)st.push_back(s);
        }
        if(best){cs++;solve(c,st);}
    }
    assert(cs==406);
    cerr<<cs;
    for(auto v:countRank)cerr<<" "<<v;

    for(auto v:survive)cerr<<" "<<v;
    cerr<<endl;
}
