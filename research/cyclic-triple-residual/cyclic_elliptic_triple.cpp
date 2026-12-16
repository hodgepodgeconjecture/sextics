// Local conditions in cyclic-elliptic-triple.md over F_5 and F_25.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>

using namespace std;
using F = int;
constexpr int N=625;
int sumtab[N][N], prodtab[N][N], reciprocal[N], square_root[N];

F sum(F x, F y) { return sumtab[x][y]; }
F mul(F x, F y) { return prodtab[x][y]; }
F sub(F x, F y) { return sum(x,mul(4,y)); }
F divide(F x, F y) { assert(y); return mul(x,reciprocal[y]); }
F sq(F x) { return mul(x,x); }
F fifth(F x) { return mul(sq(sq(x)),x); }

// Base-five digits in the order 1,w,t,wt with w^2=2 and t^2=w.
// The norm of w is 3 in F_5, so w is nonsquare in F_25.
void field() {
    for (int i=0; i<N; ++i) for (int j=0; j<N; ++j) {
        int x[4]={i%5,i/5%5,i/25%5,i/125};
        int y[4]={j%5,j/5%5,j/25%5,j/125};
        int z[4]={};
        for(int k=3;k>=0;--k) {
            sumtab[i][j]=5*sumtab[i][j]+(x[k]+y[k])%5;
            for(int l=0;l<4;++l) {
                int d=(k/2+l/2)+2*(k%2+l%2);
                z[(d%4)/2+2*(d%2)]+=x[k]*y[l]*(d<4?1:2);
            }
        }
        for(int k=3;k>=0;--k) prodtab[i][j]=5*prodtab[i][j]+z[k]%5;
        if(prodtab[i][j]==1) reciprocal[i]=j;
    }
    fill(square_root,square_root+N,-1);
    for(int i=N-1;i>=0;--i) {
        if(i) assert(mul(i,reciprocal[i])==1);
        square_root[sq(i)]=i;
    }
}

// Index the roots of X^3+p X+q. Multiplicities are immaterial.
struct Roots {
    int n=0;
    F value[3]={};
    void push(F x) { assert(n<3); value[n++]=x; }
};
Roots cubic[N][N];
void tabulate() {
    for(int p=0;p<N;++p) for(int x=0;x<N;++x) {
        int q=sub(0,mul(x,sum(sq(x),p)));
        cubic[p][q].push(x);
    }
}

Roots roots(F a, F b, F c, F d) {
    if(a) {
        F s=divide(b,mul(3,a));
        F p=sub(divide(c,a),mul(3,sq(s)));
        F q=sub(divide(d,a),mul(s,sum(p,sq(s))));
        Roots r=cubic[p][q];
        for(int i=0;i<r.n;++i) r.value[i]=sub(r.value[i],s);
        return r;
    }
    Roots r;
    if(b) {
        F h=divide(c,mul(2,b));
        F t=square_root[sub(sq(h),divide(d,b))];
        if(t>=0) {
            r.push(sub(t,h));
            if(t) r.push(sub(0,sum(t,h)));
        }
    } else if(c) r.push(divide(sub(0,d),c));
    return r;
}

// Descending powers with the leading coefficient at position zero.
template<size_t M, size_t L>
auto operator*(const array<F,M>& p, const array<F,L>& q) {
    array<F,M+L-1> r{};
    for(size_t i=0;i<M;++i) for(size_t j=0;j<L;++j)
        r[i+j]=sum(r[i+j],mul(p[i],q[j]));
    return r;
}

struct Sheet {
    F V, A, B, a, f, W=0, g=0, c=0;
    F slope() const { return mul(V,sub(2,V)); }
    array<F,12> eval(F D,F b) const {
        array<F,4> U{1,f,g,c}, T{1,sum(f,A),sum(g,a),sum(c,b)};
        array<F,3> Q{1,0,D}, R{1,B,sum(D,W)};
        auto left=Q*U*U*U, right=Q*T*T*T, mid=U*Q*Q*Q*R;
        array<F,12> P{};
        for(int i=0;i<12;++i) {
            P[i]=sum(mul(sq(V),sum(mul(2,left[i]),right[i])),mul(mul(2,V),mid[i]));
        }
        // Subtract 2(Q^5 M+M^5 R), M=B Z+W, R=Q+M.
        for(int i:{0,1}) {
            F u=i?W:B;
            P[i]=sub(P[i],mul(2,u));
            P[10+i]=sub(P[10+i],mul(2,mul(fifth(D),u)));
            for(int j=0;j<3;++j) {
                int k=4+5*i+j;
                P[k]=sub(P[k],mul(2,mul(fifth(u),R[j])));
            }
        }
        return P;
    }
    array<F,12> solve(F D,F b) {
        g=c=0;
        g=divide(sub(0,eval(D,b)[2]),slope());
        c=divide(sub(0,eval(D,b)[3]),slope());
        auto P=eval(D,b);
        for(int i=0;i<=3;++i) assert(!P[i]);
        return P;
    }
};

// After W,g,c, the next equations are L_i(D) b+R_i(D)=0.
// L_0 is constant, L_1 affine and both R_i are quadratic at most.
struct Equation {
    F u,v,r,s,t;
    F linear(F D) const { return sum(mul(u,D),v); }
    F rest(F D) const { return sum(mul(sum(mul(r,D),s),D),t); }
};
struct Entry { F f,D,b,normalized,second; };
long long tested, passing;
vector<Entry> sheet(int limit, F V, F A, F B, F a) {
    vector<Entry> entries;
    for(F f=0;f<limit;++f) {
        Sheet E{V,A,B,a,f};
        E.W=divide(E.eval(0,0)[1],2);
        auto z=E.solve(0,0), p=E.solve(1,0), m=E.solve(4,0);
        auto b0=E.solve(0,1), b1=E.solve(1,1);
        auto eq=[&](int i) {
            F v=sub(b0[i],z[i]);
            return Equation{sub(sub(b1[i],p[i]),v),v,
                sub(divide(sum(p[i],m[i]),2),z[i]),divide(sub(p[i],m[i]),2),z[i]};
        };
        Equation x=eq(4), y=eq(5);
        assert(!x.u);
        // Resultant in b, including degree drops and the identically zero case.
        F k3=mul(y.u,x.r);
        F k2=sub(sum(mul(y.u,x.s),mul(y.v,x.r)),mul(x.v,y.r));
        F k1=sub(sum(mul(y.u,x.t),mul(y.v,x.s)),mul(x.v,y.s));
        F k0=sub(mul(y.v,x.t),mul(x.v,y.t));
        auto test=[&](F D) {
            if(D>=limit) return;
            auto check=[&](F b) {
                if(b>=limit) return;
                auto P=E.solve(D,b);
                if(P[4] || P[5] || P[6] || P[7]) return;
                // Return to the common coordinate with u_2=0 before comparing P_2.
                entries.push_back({f,D,b,divide(P[8],fifth(V)),
                                   divide(sub(P[9],mul(f,P[8])),fifth(V))});
            };
            if(x.v) check(divide(sub(0,x.rest(D)),x.v));
            else if(y.linear(D)) check(divide(sub(0,y.rest(D)),y.linear(D)));
            else if(!x.rest(D) && !y.rest(D)) for(int b=0;b<limit;++b) check(b);
        };
        if(k3 || k2 || k1 || k0) {
            Roots r=roots(k3,k2,k1,k0);
            for(int i=0;i<r.n;++i) {
                F d=r.value[i];
                assert(!sum(k0,mul(d,sum(k1,mul(d,sum(k2,mul(k3,d)))))));
                test(d);
            }
        } else for(int D=0;D<limit;++D) test(D);
    }
    return entries;
}

int main() {
    field();
    for(int i=0;i<25;++i) assert(fifth(fifth(i))==i);
    tabulate();
    for(int n:{5,25}) {
        tested=passing=0;
        for(int h=1;h<n;++h) if(h!=1 && h!=4) {
            int s=square_root[h];
            assert(s>=0 && sq(s)==h);
            if(s>=n) assert((n==5?fifth(s):fifth(fifth(s)))==mul(4,s));
            F B=mul(4,sum(h,1));
            for(int A=1;A<n;++A) for(int a=0;a<n;++a) {
                bool split=s<n;
                auto l=sheet(split?n:n*n,sum(3,s),A,B,a);
                if(l.empty()) continue;
                auto r=split?sheet(n,sub(3,s),A,B,a):vector<Entry>{};
                for(auto x:l) {
                    if(!split) {
                        ++tested;
                        if(x.normalized<n) {
                            assert(x.second<n);
                            ++passing;
                            cout<<"nonsplit "<<n<<" "<<h<<" "<<A<<" "<<a<<" "<<x.f<<" "<<x.D<<" "<<x.b<<endl;
                        }
                    } else for(auto y:r) {
                        ++tested;
                        if(x.normalized==y.normalized) {
                            ++passing;
                            cout<<"split "<<n<<" "<<h<<" "<<A<<" "<<a<<" "<<x.f<<" "<<x.D<<" "<<x.b<<" "<<y.f<<" "<<y.D<<" "<<y.b<<endl;
                        }
                    }
                }
            }
        }
        assert(tested==(n==5?2:36) && passing==(n==5?0:2));
        cout<<n<<" through fourth "<<tested<<" through third "<<passing<<endl;
    }
}
