// Candidate directions for the 1291-line star. Compile with C++17.
// The Python replay verifies all 1290 directions by direct substitution.
// Prepared with OpenAI Codex assistance.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;

namespace {
// Base-five digits in increasing degree modulo X^6 + X^4 + 4X^3 + X^2 + 2.
constexpr int q = 15625;
int powers[2*q], logs[q], zech[q], negatives[q];

int add_digits(int a, int b) {
    int c = 0;
    for (int i = 1; i < q; i *= 5) {
        c += (a%5 + b%5)%5 * i;
        a /= 5;
        b /= 5;
    }
    return c;
}

void init() {
    fill(logs, logs+q, -1);
    int a = 1;
    for (int i = 0; i < q-1; ++i) {
        assert(a && logs[a] == -1);
        powers[i] = powers[i+q-1] = a;
        logs[a] = i;
        int d = a/(q/5);
        a = (a*5)%q;
        if (d) for (int j = 0; j < 5-d; ++j)
            a = add_digits(a, 2+25+4*125+625);
    }
    assert(a == 1);
    for (int i = 0; i < q-1; ++i) {
        zech[i] = logs[add_digits(1, powers[i])];
        negatives[powers[i]] = powers[i+(q-1)/2];
    }
}

struct F {
    int v;
    F(int a = 0) : v(a) {}
    explicit operator bool() const { return v != 0; }
    F operator+(F b) const {
        if (!v || !b.v) return v+b.v;
        int i = logs[v], d = logs[b.v]-i;
        int z = zech[d < 0 ? d+q-1 : d];
        return z < 0 ? 0 : powers[i+z];
    }
    F operator-() const { return negatives[v]; }
    F operator-(F b) const { return *this + (-b); }
    F operator*(F b) const { return v && b.v ? powers[logs[v]+logs[b.v]] : 0; }
    F operator/(F b) const {
        assert(b);
        return v ? powers[logs[v]-logs[b.v]+q-1] : 0;
    }
    F& operator+=(F b) { return *this = *this+b; }
    F& operator-=(F b) { return *this = *this-b; }
    F& operator*=(F b) { return *this = *this*b; }
    F pow(int n) const { return !n ? 1 : v ? powers[logs[v]*n%(q-1)] : 0; }
};

F embed(int d) {
    F b = F(5).pow(126);
    assert(!(b.pow(3)+F(3)*b+F(3)));
    return F(d%5)+F(d/5%5)*b+F(d/25)*b*b;
}

using Point = array<F,6>;
using Poly = vector<F>;
using Form = array<array<F,7>,7>;  // exponents of the first two variables
using Triple = array<int,3>;
constexpr int terms[6][6] = {
    {0,0,0,1,3,4}, {0,0,0,2,2,2}, {0,0,3,4,5,5},
    {0,1,4,4,4,5}, {0,2,2,2,4,5}, {1,2,2,2,3,4}
};

F H(const Point &a, const Point &b) {
    F u;
    for (int i = 0; i < 6; ++i) u += a[i].pow(5)*b[i];
    return u;
}

// Restrict H(D,D), E3(D,P), E4(D,P) to the three directions.
// For the pure terms use binom(6,h)/5 mod 5 before adding the mixed terms.
array<Form,3> equations(const Point &P, const array<Point,3> &D) {
    array<Form,3> out{};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
        out[0][5*(i==0)+(j==0)][5*(i==1)+(j==1)] = H(D[i],D[j]);
    for (int t = 0; t < 6; ++t) {
        Form v{};
        v[0][0] = 1;
        for (int h = 1; h <= 3; ++h) {
            Form w{};
            for (int a = 0; a < h; ++a) for (int b = 0; a+b < h; ++b) {
                w[a+1][b] += D[0][t]*v[a][b];
                w[a][b+1] += D[1][t]*v[a][b];
                w[a][b] += D[2][t]*v[a][b];
            }
            v = w;
            if (h >= 2) {
                F scale = F(h == 3 ? 4 : 3)*P[t].pow(6-h);
                for (int a = 0; a <= h; ++a) for (int b = 0; a+b <= h; ++b)
                    out[4-h][a][b] += scale*v[a][b];
            }
        }
    }
    for (auto &term : terms) {
        array<Form,4> g{};
        g[0][0][0] = 3;
        for (int i : term) {
            for (int h = 3; h >= 0; --h)
                for (int a = 0; a <= h; ++a) for (int b = 0; a+b <= h; ++b) {
                    F u = g[h][a][b]*P[i];
                    if (a) u += g[h-1][a-1][b]*D[0][i];
                    if (b) u += g[h-1][a][b-1]*D[1][i];
                    if (h > a+b) u += g[h-1][a][b]*D[2][i];
                    g[h][a][b] = u;
                }
        }
        for (int h : {2,3}) for (int a = 0; a <= h; ++a)
            for (int b = 0; a+b <= h; ++b) out[4-h][a][b] += g[h][a][b];
    }
    return out;
}

// Degree-nine Macaulay matrix. Return three entries of the adjugate
// applied to a fixed vector, together with the determinant.
Poly sample(const vector<Triple> &mon, const array<Form,3> &G) {
    Triple d{6,3,2};
    int n = int(mon.size());
    vector<Poly> mat(n, Poly(n+1));
    for (int k = 0; k < n; ++k) {
        auto u = mon[k];
        int i = 0;
        while (u[i] < d[i]) ++i;
        u[i] -= d[i];
        for (int j = 0; j < n; ++j) {
            auto v = mon[j];
            if (v[0] >= u[0] && v[1] >= u[1] && v[2] >= u[2])
                mat[k][j] = G[i][v[0]-u[0]][v[1]-u[1]];
        }
        mat[k][n] = embed((k*19+4)%125);
    }
    F val = 1;
    for (int i = 0; i < n; ++i) {
        int k = i;
        while (k < n && !mat[k][i]) ++k;
        if (k == n) return {};
        if (k != i) {
            swap(mat[k],mat[i]);
            val = -val;
        }
        val *= mat[i][i];
        F inv = F(1)/mat[i][i];
        for (int j = i+1; j <= n; ++j) mat[i][j] *= inv;
        for (int k = i+1; k < n; ++k) if (mat[k][i]) {
            F z = mat[k][i];
            for (int l = i+1; l <= n; ++l) mat[k][l] -= z*mat[i][l];
        }
    }
    Poly sol(n);
    for (int i = n-1; i >= 0; --i) {
        sol[i] = mat[i][n]*val;
        for (int j = i+1; j < n; ++j) sol[i] -= mat[i][j]*sol[j];
    }
    return {sol[0],sol[1],sol[2],val};
}

F eval(const Poly &p, F t) {
    F a;
    for (auto i = p.rbegin(); i != p.rend(); ++i) a = a*t+*i;
    return a;
}

constexpr int degree = 5367;
Poly interpolate(const vector<pair<F,F>> &data) {
    assert(int(data.size()) > degree);
    Poly result, prod(1,1);
    for (int j = 0; j <= degree; ++j) {
        auto [x,y] = data[j];
        F c = (y-eval(result,x))/eval(prod,x);
        result.push_back(0);
        for (int i = 0; i <= j; ++i) result[i] += c*prod[i];
        prod.push_back(0);
        for (int i = j+1; i >= 1; --i) prod[i] = prod[i-1]-prod[i]*x;
        prod[0] *= -x;
    }
    while (!result.empty() && !result.back()) result.pop_back();
    for (auto [x,y] : data) assert(!(eval(result,x)-y));
    return result;
}
}  // namespace

int main() {
    init();
    Point A{29,92,1,17,0,26}, B{39,72,20,70,1,43};
    for (auto &x : A) x = embed(x.v);
    for (auto &x : B) x = embed(x.v);
    vector<Triple> mon;
    for (int i = 9; i >= 0; --i) for (int j = 9-i; j >= 0; --j)
        mon.push_back({i,j,9-i-j});
    vector<pair<F,F>> data[4];
    for (int u = 0; u < q-1; ++u) {
        F z = powers[u];
        Point P, x, y;
        for (int i = 0; i < 6; ++i) {
            P[i] = B[i]+z.pow(5)*A[i];
            x[i] = P[i].pow(5);
            y[i] = P[i].pow(q/5);
        }
        F c = x[0]*y[1]-x[1]*y[0];
        if (!c) continue;
        array<Point,3> D{};
        int a = 0;
        for (int j : {2,3,5}) {
            auto &v = D[a++];
            v[j] = c;
            v[0] = y[j]*x[1]-x[j]*y[1];
            v[1] = x[j]*y[0]-y[j]*x[0];
            assert(!H(v,P) && !H(P,v));
        }
        auto vals = sample(mon,equations(P,D));
        if (vals.empty()) continue;
        for (int i = 0; i < 4; ++i) data[i].emplace_back(z,vals[i]);
        if (data[0].size() > degree+15) break;
    }
    vector<int> inverse(q,-1);
    for (int i = 0; i < 125; ++i) inverse[embed(i).v] = i;
    for (auto &row : data) {
        for (auto x : interpolate(row)) {
            assert(inverse[x.v] >= 0);
            cout << inverse[x.v] << ' ';
        }
        cout << '\n';
    }
}
