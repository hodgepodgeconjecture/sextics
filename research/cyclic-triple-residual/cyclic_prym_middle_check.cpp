// A second coefficient expansion at 37 using univariate powers and
// factorial units. Prepared with OpenAI Codex assistance.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>

namespace {
constexpr int p = 37, mod = p*p*p, top = 3*p-3;
int polys[top+1][top+1][2*top+1];
int unit[top+1], inv[top+1], fives[top+1], sevens[top+1];

int mul(int a, int b) {
    return int((std::int64_t(a)*b) % mod);
}
int inverse(int a) {
    int x = 1;
    for (int e=mod-mod/p-1; e; e>>=1) {
        if (e&1) x = mul(x, a);
        a = mul(a, a);
    }
    return x;
}
void setup() {
    unit[0] = inv[0] = fives[0] = sevens[0] = 1;
    for (int i=1; i<=top; ++i) {
        unit[i] = mul(unit[i-1], i%p ? i : i/p);
        inv[i] = inverse(unit[i]);
        assert(mul(unit[i], inv[i]) == 1);
        fives[i] = mul(fives[i-1], 5);
        sevens[i] = mul(sevens[i-1], 7);
    }
    // [z^i] (7 + 5z + 7z^2)^k (1 + z)^s
    polys[0][0][0] = 1;
    for (int k=0; k<=top; ++k) {
        if (k)
            for (int i=0; i<=2*(k-1); ++i) {
                for (int j=0; j<3; ++j) {
                    int& v = polys[k][0][i+j];
                    v = (v + (j==1 ? 5 : 7)*polys[k-1][0][i])%mod;
                }
            }
        for (int s=1; s+k<=top; ++s)
            for (int i=0; i<=2*k+s; ++i)
                polys[k][s][i] = (polys[k][s-1][i] + (i ? polys[k][s-1][i-1] : 0))%mod;
    }
}

int coefficient(int n, int u, int v, int t, int x, int y, int w) {
    assert(n==p-3 || n==2*p-2 || n==2*p-3 || n==3*p-3);
    assert(u+v+t+x+y+w==6*n);
    if (t%3 || (u-w)%3 || (x+y-w-2*v)%6) return 0;
    int sum = 0;
    for (int pw=0; 6*pw<=w; ++pw) {
        int i = (u-w+6*pw)/3;
        if (i<0) continue;
        for (int d=0; d<=x && d<=y && 2*d+6*pw<=w; ++d) {
            int N = w-2*d-6*pw;
            if (d+N>y || d+N>n) continue;
            int first = ((x-d+N-v)%6+6)%6;
            for (int r=first; r<=N && 3*r<=t; r+=6) {
                int j = t/3-r;
                int bound = std::min({n-d-N, x-d, v+r-N, y-d-3*N+2*r, i+j});
                for (int s=(x-d)%6; s<=bound; s+=6) {
                    if ((i+j-s)%2) continue;
                    int k = (i+j-s)/2;
                    int vx = (v+r-N-s)/6, xx = (x-d-s)/6;
                    int yy = (y-d-3*N+2*r-s)/6;
                    assert(6*vx+s+N-r==v && 6*xx+s+d==x);
                    assert(6*yy+s+d+3*N-2*r==y);
                    assert(pw+d+N+vx+xx+yy+s+k==n && i<=2*k+s);
                    int value = polys[k][s][i];
                    if (!value) continue;
                    int ord = n/p;
                    for (int q : {pw,d,r,N-r,vx,xx,yy,s,k}) {
                        ord -= q/p;
                        value = mul(value, inv[q]);
                    }
                    assert(ord>=0 && ord<=2);
                    value = mul(value, unit[n]);
                    value = mul(value, fives[d+N+s]);
                    value = mul(value, sevens[vx+xx+yy+pw]);
                    value = mul(value, ord==0 ? 1 : ord==1 ? p : p*p);
                    sum = (sum+value)%mod;
                }
            }
        }
    }
    return sum;
}
}  // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    setup();
    int n,u,v,t,x,y,w;
    while (std::cin>>n>>u>>v>>t>>x>>y>>w)
        std::cout<<coefficient(n,u,v,t,x,y,w)<<'\n';
    return 0;
}
