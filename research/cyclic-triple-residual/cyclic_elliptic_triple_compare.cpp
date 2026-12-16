// Sylvester determinants in a for cyclic-elliptic-triple-projection.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>

using namespace std;
using F = int;
constexpr int L = 390624;
int ecode[L], logc[L+1], zech[2*L];

// GF(625) with t^4=2 embeds by t=u^2 in GF(5^8) with u^8=2.
int embed(int x) {
    return x%5+25*(x/5%5)+625*(x/25%5)+15625*(x/125%5);
}
int descend(int x) {
    int c = x%5+5*(x/25%5)+25*(x/625%5)+125*(x/15625%5);
    assert(embed(c) == x);
    return c;
}
int product(int x, int y) {
    int t[8] = {};
    for (int i = 0; i < 8 && x; i++, x /= 5) if (x%5) {
        for (int j = 0, w = y; j < 8 && w; j++, w /= 5)
            t[(i+j)%8] += (i+j >= 8 ? 2 : 1)*(x%5)*(w%5);
    }
    int m = 0;
    for (int i = 7; i >= 0; i--) m = 5*m+t[i]%5;
    return m;
}

void init() {
    // Find a primitive element by checking the full period.
    logc[0] = -1;
    int g = 5;
    for (; g <= L; g++) {
        int x = 1, n = 0;
        do {
            x = product(x,g);
            assert(x && n < L);
            n++;
        } while (x != 1);
        if (n == L) break;
    }
    assert(g <= L);
    int x = 1;
    for (int j = 0; j < L; j++) {
        ecode[j] = x;
        logc[x] = j;
        x = product(x,g);
    }
    for (int j = 0; j < 2*L; j++) {
        int v = ecode[j%L];
        zech[j] = logc[v-v%5+(v+1)%5];
    }
}

// Exponents of the primitive element, with -1 for zero.
F mul(F a, F b) {
    int t = a+b;
    return min(a,b)<0 ? -1 : (t >= L ? t-L : t);
}
F power(F a, int k) { return a < 0 ? -1 : (a*k)%L; }
F neg(F a) { return mul(a,L/2); }
F add(F a, F b) {
    if (a < 0) return b;
    if (b < 0) return a;
    return mul(a,zech[L-a+b]);
}
F inverse(F a) {
    assert(a >= 0);
    return a ? L-a : 0;
}

using Poly = vector<F>;
using Out = array<F,3>;
bool fixed_lambda;
vector<Poly> co[2][4];
int degrees[4];
F den[2][2];

void input() {
    for (int s = 0; s < (fixed_lambda ? 1 : 2); s++)
        for (int i = 0; i < (fixed_lambda ? 1 : 4); i++) {
            int h,w;
            cin >> h >> w;
            assert(cin && (h == array<int,4>{71,67,71,72}[i]));
            for (int a = 0; a < h; a++) {
                Poly p,q;
                for (int j = 0; j < w; j++) {
                    int t;
                    cin >> t;
                    assert(cin && 0 <= t && t < (fixed_lambda ? 5 : 625));
                    int c = logc[embed(t)];
                    p.push_back(c);
                    q.push_back(j%2 ? neg(c) : c);
                }
                while (p.size() && p.back() < 0) p.pop_back(), q.pop_back();
                degrees[i] = max(degrees[i],int(p.size())-1+(fixed_lambda ? 4 : 2)*a);
                co[s][i].push_back(p);
                if (fixed_lambda) co[1][i].push_back(q);
            }
        }
}

Out sample(F x) {
    constexpr int n = 140;
    Poly E[2][4];
    for (int s = 0; s < 2; s++) for (int i = 0; i < 4; i++)
        for (auto &p : co[s][i]) {
            int y = -1;
            for (int k = int(p.size())-1; k >= 0; k--) y = add(mul(x,y),p[k]);
            E[s][i].push_back(y);
        }
    // A Sylvester determinant and two more with its last row replaced.
    F T[n][n], det = 0;
    int ord[n];
    bool found[n] = {};
    for (int i = 0; i < n-1; i++) {
        F p[n];
        fill(p,p+n,-1);
        copy(E[i/70][0].begin(),E[i/70][0].end(),p+i%70);
        int k = n-1;
        for (; k >= 0; k--) if (p[k] >= 0) {
            if (!found[k]) {
                det = mul(det,p[k]);
                F inv = inverse(p[k]);
                for (int t = 0; t <= k; t++) T[k][t] = mul(p[t],inv);
                found[k] = true;
                ord[i] = k;
                break;
            }
            F m = neg(p[k]);
            for (int t = 0; t < k; t++) p[t] = add(p[t],mul(m,T[k][t]));
        }
        if (k < 0) return {-1,-1,-1};
    }
    int pos = find(found,found+n,false)-found;
    assert(pos < n);
    ord[n-1] = pos;
    for (int i = 0; i < n; i++) while (ord[i] != i) {
        int k = ord[i];
        ord[i] = ord[k];
        ord[k] = k;
        det = neg(det);
    }
    Poly func(n,-1);
    func[pos] = det;
    for (int j = pos+1; j < n; j++) {
        int c = -1;
        for (int k = pos; k < j; k++) c = add(c,mul(T[j][k],func[k]));
        func[j] = neg(c);
    }
    Out ans = {-1,-1,-1};
    for (int k = 0; k <= 70; k++) ans[0] = add(ans[0],mul(func[69+k],E[1][0][k]));
    if (fixed_lambda) return ans;
    for (int j = 0; j < 2; j++) {
        int y = -1;
        for (int s = 0; s < 2; s++) {
            int z = -1;
            for (int k = 0; k <= 70+j; k++) for (int l = 0; l <= 66; l++)
                z = add(z,mul(func[k+l],mul(E[s][2+j][k],E[1-s][1][l])));
            y = add(y,mul(den[1-s][j],s ? neg(z) : z));
        }
        ans[j+1] = y;
    }
    return ans;
}

// Unnormalized inverse transform on the subgroup of order m.
Poly dft(const Poly &p) {
    int m = p.size();
    if (m == 1) return p;
    int d = 2;
    while (m%d) d++;
    int r = m/d;
    vector<Poly> w;
    for (int i = 0; i < d; i++) {
        Poly a;
        for (int j = i; j < m; j += d) a.push_back(p[j]);
        w.push_back(dft(a));
    }
    Poly out(m,-1);
    for (int k = 0; k < m; k++) for (int i = 0; i < d; i++) {
        int e = L/m*((m-k)*i%m);
        out[k] = add(out[k],mul(w[i][k%r],e));
    }
    return out;
}

int main(int argc, char **argv) {
    assert(argc == 2);
    string mode = argv[1];
    init();
    fixed_lambda = mode == "lambda";
    input();
    if (!fixed_lambda) {
        assert(mode == "test" || mode == "h2" || mode == "h1");
        for (int s = 0; s < 2; s++) {
            int u = mode == "test" ? (s ? 23 : 8) : (s ? 103 : 28);
            F v = logc[embed(u)];
            for (int j = 0; j < 2; j++)
                den[s][j] = mode == "h1" ? logc[s ? 2 : 1] :
                    mul(power(v,3),power(add(v,logc[3]),5+j));
        }
    }
    int q = fixed_lambda ? 5 : 625;
    int b0 = 140*degrees[0]-(fixed_lambda ? 4 : 2)*4900;
    int b = fixed_lambda ? b0 : 139*degrees[0]+degrees[1]+max(degrees[2],degrees[3])-2*(4900+69);
    int m = fixed_lambda ? L/8 : L/32;
    assert(max(b,b0) < m);
    vector<int> reps, vis(m);
    for (int i = 0; i < m; i++) if (!vis[i]) {
        reps.push_back(i);
        int k = i;
        do {
            vis[k] = 1;
            k = k*q%m;
        } while (k != i);
    }
    vector<Out> val(m);
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < int(reps.size()); i++) {
        int k = reps[i];
        Out a = sample(k*(L/m));
        do {
            val[k] = a;
            for (int &c : a) c = power(c,q);
            k = k*q%m;
        } while (k != reps[i]);
        assert(a == val[k]);
    }
    for (int j = 0; j < (fixed_lambda ? 1 : 3); j++) {
        Poly y;
        for (auto &t : val) y.push_back(t[j]);
        auto p = dft(y);
        int degree = -1;
        for (int i = 0; i < m; i++) if (p[i] >= 0) {
            int c = descend(ecode[mul(p[i], inverse(logc[m%5]))]);
            assert(c < q);
            cout << j << " " << i << " " << c << "\n";
            degree = i;
        }
        assert(degree >= 0 && degree <= (j ? b : b0));
    }
}
