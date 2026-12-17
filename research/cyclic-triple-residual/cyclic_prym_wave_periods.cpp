// Taylor coefficients on one moving secant. Use the companion Python replay.
// C++17. Prepared with OpenAI Codex assistance.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;

#ifndef PC
#define PC 13
#endif
constexpr int p = PC;
static_assert(p == 13 || p == 19);
int mod(int n) {
    n %= p;
    return n < 0 ? n + p : n;
}
int power(int x, int n) {
    int r = 1;
    while (n) {
        if (n & 1)
            r = r * x % p;
        x = x * x % p;
        n /= 2;
    }
    return r;
}
int inv(int x) {
    assert(x % p);
    return power(mod(x), p - 2);
}
// Coefficients in F_p[X,Y]/(X^p,Y^p), X=delta z, Y=delta a.
struct A {
    int a[p][p]{};
    A(int n = 0) { a[0][0] = mod(n); }
    int c() const { return a[0][0]; }
    bool zero() const {
        for (auto &r : a)
            for (int i : r)
                if (i)
                    return false;
        return true;
    }
    int top() const { return a[p - 1][p - 1]; }
};
#define FOR                                                                                        \
    for (int i = 0; i < p; i++)                                                                    \
        for (int j = 0; j < p; j++)
A operator+(const A &a, const A &b) {
    A c;
    FOR c.a[i][j] = (a.a[i][j] + b.a[i][j]) % p;
    return c;
}
A operator-(const A &a, const A &b) {
    A c;
    FOR c.a[i][j] = (a.a[i][j] + p - b.a[i][j]) % p;
    return c;
}
A operator*(const A &a, int s) {
    A c;
    s = mod(s);
    FOR c.a[i][j] = a.a[i][j] * s % p;
    return c;
}
A operator*(int s, const A &a) {
    return a * s;
}
A operator*(const A &a, const A &b) {
    A c;
    FOR if (int m = a.a[i][j]) {
        for (int k = 0; k < p - i; k++)
            for (int l = 0; l < p - j; l++)
                c.a[i + k][j + l] += m * b.a[k][l];
    }
    FOR c.a[i][j] %= p;
    return c;
}
A pw(A x, int n) {
    A c = 1;
    while (n) {
        if (n & 1)
            c = c * x;
        n /= 2;
        if (n)
            x = x * x;
    }
    return c;
}
A recip(const A &x) {
    return pw(x, p - 1) * inv(x.c());
}
A dz(A x) {
    A c;
    FOR if (i) c.a[i - 1][j] = x.a[i][j] * i % p;
    return c;
}
A da(A x) {
    A c;
    FOR if (j) c.a[i][j - 1] = x.a[i][j] * j % p;
    return c;
}

#undef FOR
int ord;
// Lazy power series in epsilon. Each gate stores coefficients of one operation.
struct gate {
    int l, r;
    char op;
    vector<A> a;
};
vector<gate> gates;
struct J {
    int i = 0;
    J(int n = 0) {
        if (n) {
            i = gates.size();
            gates.push_back({0, 0, 'v', vector<A>(ord + 1)});
            gates[i].a[0] = n;
        }
    }
    J(A a) {
        i = gates.size();
        gates.push_back({0, 0, 'v', vector<A>(ord + 1)});
        gates[i].a[0] = a;
    }
    J(int l, int r, char op) {
        i = gates.size();
        gates.push_back({l, r, op, vector<A>(ord + 1)});
    }
    A &operator[](int h) { return gates[i].a[h]; }
};
J operator+(J a, J b) {
    if (!a.i)
        return b;
    if (!b.i)
        return a;
    return J(a.i, b.i, '+');
}
J operator-(J a, J b) {
    if (!b.i)
        return a;
    return J(a.i, b.i, '-');
}
J operator*(J a, J b) {
    if (!a.i || !b.i)
        return 0;
    return J(a.i, b.i, '*');
}
void advance(int h, int start = 0) {
    for (int i = start; i < (int)gates.size(); i++) {
        auto &g = gates[i];
        if (g.op == 'v')
            continue;
        auto &a = gates[g.l].a, &b = gates[g.r].a;
        A c;
        if (g.op == '+')
            c = a[h] + b[h];
        else if (g.op == '-')
            c = a[h] - b[h];
        else {
            for (int j = 0; j <= h; j++)
                if (!a[j].zero() && !b[h - j].zero())
                    c = c + a[j] * b[h - j];
        }
        g.a[h] = c;
    }
}
// A polynomial in the line coordinate t, of degree at most six.
template <class T> struct P {
    T a[7];
    int d = 0;
    P(T x = T(0)) { a[0] = x; }
    T &operator[](int h) {
        d = max(d, h);
        return a[h];
    }
};
template <class T> P<T> operator+(P<T> a, P<T> b) {
    for (int i = 0; i <= b.d; i++)
        a[i] = a.a[i] + b.a[i];
    return a;
}
template <class T> P<T> operator-(P<T> a, P<T> b) {
    for (int i = 0; i <= b.d; i++)
        a[i] = a.a[i] - b.a[i];
    return a;
}
template <class T> P<T> operator*(P<T> a, P<T> b) {
    P<T> c;
    assert(a.d + b.d <= 6);
    for (int i = 0; i <= a.d; i++)
        for (int j = 0; j <= b.d; j++)
            c[i + j] = c.a[i + j] + a.a[i] * b.a[j];
    return c;
}
template <class T> P<T> operator*(T b, P<T> a) {
    for (int i = 0; i <= a.d; i++)
        a.a[i] = b * a.a[i];
    return a;
}
const int k = 5 * inv(7) % p;
struct params {
    A z, a, w, D, M, B, C, g1, g2, g3;
    params(int z0, int a0) : z(z0), a(a0) {
        z.a[1][0] = 1;
        a.a[0][1] = 1;
        w = z * z - 4;
        D = w - 4 * k * k * a;
        A r = k * k * recip(D);
        M = a * r * w;
        B = 2 * a * r * (w + 2 * k);
        C = r * (1 + a * (w + 4 * k));
        g1 = recip(3 * z);
        g2 = recip(27 * z * z);
        g3 = recip(z);
    }
};
// Lift both triple roots before lifting the secant.
pair<A, A> cusp(const params &b, int x0, int t0) {
    A x = x0, t = t0;
    for (int h = 1; h < 2 * p; h *= 2) {
        A m = k * x + b.M, g = m * b.g1;
        A u = pw(x, 6) + pw(t, 6) + 1 + b.C * x * x * t * t - b.z * pw(g, 3);
        A v = (k + b.B * x) * t + m * g;
        A ux = 6 * pw(x, 5) + 2 * b.C * x * t * t - k * g * g;
        A ut = 6 * pw(t, 5) + 2 * b.C * x * x * t;
        A vx = b.B * t + 2 * k * g, vt = k + b.B * x;
        A ri = recip(ux * vt - ut * vx);
        x = x + ri * (ut * v - vt * u);
        t = t + ri * (vx * u - ux * v);
    }
    return {x, t};
}
using vec = array<A, 12>;
using mat = array<vec, 12>;
vec initial(params &b, int x0, int t0, int y0, int u0) {
    auto [x, t] = cusp(b, x0, t0);
    auto [y, u] = cusp(b, y0, u0);
    A s = (x - y) * recip(t - u);
    A c = x - s * t;
    vec v{};
    v[0] = s;
    v[1] = c;
    v[2] = t * u;
    v[3] = 0 - t - u;
    P<A> X(c);
    X[1] = s;
    P<A> T;
    T[1] = 1;
    auto m = A(k) * X + P<A>(b.M);
    auto n = (P<A>(k) + b.B * X) * T;
    auto X2 = X * X, T2 = T * T;
    auto o = X2 * X2 * X2 + T2 * T2 * T2 + P<A>(1) + b.C * (X2 * T2);
    auto I = (A(0) - b.g3) * (n + b.g1 * (m * m));
    auto G = (A(0) - b.g3) * (o + b.g1 * (m * n) + (2 * b.g2) * (m * m * m));
    v[4] = I.a[2] * inv(3);
    for (int i = 4; i >= 0; i--) {
        v[i + 7] = G.a[i + 2];
        G.a[i + 1] = G.a[i + 1] - v[3] * v[i + 7];
        G.a[i] = G.a[i] - v[2] * v[i + 7];
    }
    return v;
}
using jets = array<J, 12>;
// Residuals of the 5+7 scalar equations.
jets equations(params &b, jets &v, J e) {
    P<J> x(v[1]), t, X(v[2]), L, W;
    x[1] = v[0];
    t[1] = 1;
    X[1] = v[3];
    X[2] = 1;
    for (int i = 0; i < 3; i++)
        L[i] = v[4 + i];
    for (int i = 0; i < 5; i++)
        W[i] = v[7 + i];
    auto m = J(k) * x + P<J>(b.M);
    auto n = (P<J>(k) + J(b.B) * x) * t;
    auto X2 = x * x, T2 = t * t;
    auto o = X2 * X2 * X2 + T2 * T2 * T2 + P<J>(1) + J(b.C) * (X2 * T2);
    auto I = J(b.g3) * (n + J(b.g1) * (m * m));
    auto G = J(b.g3) * (o + J(b.g1) * (m * n) + J(2 * b.g2) * (m * m * m));
    auto r = I + J(3) * (X * L) + J(3) * e * e * (L * L) - e * W;
    auto q = G + X * W + e * e * e * (L * L * L);
    jets out;
    for (int i = 0; i < 5; i++)
        out[i] = r[i];
    for (int i = 0; i < 7; i++)
        out[i + 5] = q[i];
    return out;
}
mat inverse(mat a) {
    mat b{};
    for (int i = 0; i < 12; i++)
        b[i][i] = 1;
    for (int i = 0; i < 12; i++) {
        int j = i;
        while (j < 12 && !a[j][i].c())
            j++;
        assert(j < 12);
        swap(a[i], a[j]);
        swap(b[i], b[j]);
        A m = recip(a[i][i]);
        for (int h = 0; h < 12; h++) {
            a[i][h] = m * a[i][h];
            b[i][h] = m * b[i][h];
        }
        for (j = 0; j < 12; j++)
            if (j != i && !a[j][i].zero()) {
                A u = a[j][i];
                for (int h = 0; h < 12; h++) {
                    a[j][h] = a[j][h] - u * a[i][h];
                    b[j][h] = b[j][h] - u * b[i][h];
                }
            }
    }
    return b;
}

// One reverse derivative step for every gate in the original system.
jets dual_row(jets v, jets f, mat &l) {
    int first = gates.size();
    jets lam;
    vector<J> d(first);
    for (int i = 0; i < 12; i++) {
        lam[i] = J(A(0));
        d[f[i].i] = lam[i];
    }
    for (int i = first - 1; i > 0; i--) {
        if (!d[i].i || gates[i].op == 'v')
            continue;
        char op = gates[i].op;
        int a = gates[i].l, b = gates[i].r;
        J u, w;
        u.i = a;
        w.i = b;
        d[a] = d[a] + (op == '*' ? w * d[i] : d[i]);
        d[b] = op == '-' ? d[b] - d[i] : d[b] + (op == '*' ? u * d[i] : d[i]);
    }
    for (int h = 0; h <= ord; h++) {
        advance(h, first);
        for (int i = 0; i < 12; i++) {
            A r;
            for (int j = 0; j < 12; j++)
                r = r - l[j][i] * d[v[j].i][h];
            lam[i][h] = r - (h == 0 ? l[0][i] : A(0));
        }
        advance(h, first);
        for (int i = 0; i < 12; i++)
            assert((d[v[i].i][h] + (i == 0 && h == 0 ? 1 : 0)).zero());
    }
    return lam;
}
using lab = array<int, 6>;
vector<lab> labels;
// Only the changes in the two depressed coefficients enter.
J motion(params &b, J s, J c, jets lam, lab e) {
    P<J> x(c), t;
    x[1] = s;
    t[1] = 1;
    P<J> one(J(1));
    auto m = J(k) * x + P<J>(b.M);
    auto n = (P<J>(k) + J(b.B) * x) * t;
    auto r = J(b.g1) * m;
    int i = e[0], j = e[1], l = e[2], h = e[3], w = e[5], u = min(i, w);
    P<J> y = one;
    for (int a = 0; a < j; a++)
        y = y * t;
    for (int a = 0; a < h; a++)
        y = y * x;
    // q variation = y R^u (b0+b1 R).
    P<J> b0, b1;
    A kd = k * recip(b.D);
    if (i == w) {
        if (l == 1)
            b0 = one;
        else {
            assert(l == 4);
            b0 = J(2 * b.a * kd * (b.w + 2 * k)) * (x * t);
            b1 = P<J>(J(2 * b.a * kd * b.w));
        }
    } else {
        A scale = kd * (i > w ? A(2) : A(0) - b.z);
        b0 = J(scale * (1 + 2 * k * b.a)) * (x * t);
        b1 = P<J>(J(scale * 2 * k * b.a));
    }
    assert(u <= 2);
    P<J> coeff[3];
    coeff[u] = y * b0;
    if (u < 2)
        coeff[u + 1] = y * b1;
    else
        assert(!b1.a[0].i);
    auto di = J(b.g3) * (coeff[1] + J(2) * (r * coeff[2]));
    auto dj = J(b.g3) * (coeff[0] + r * coeff[1] + (J(b.g1) * n + J(2) * (r * r)) * coeff[2]);
    J ds;
    for (int i = 0; i < 5; i++)
        ds = ds + di.a[i] * lam[i];
    for (int i = 0; i < 7; i++)
        ds = ds + dj.a[i] * lam[i + 5];
    return ds;
}

jets dual;
J intercept;
J lift(params &b, vec base) {
    gates.clear();
    gates.push_back({0, 0, 'v', vector<A>(ord + 1)});
    jets v;
    for (int i = 0; i < 12; i++)
        v[i] = J(base[i]);
    J e(A(0));
    auto f = equations(b, v, e);
    advance(0);
    for (auto eq : f)
        assert(eq[0].zero());
    // Compute the central Jacobian with a single test parameter per column.
    mat a;
    for (int j = 0; j < 12; j++) {
        v[j][1] = 1;
        advance(1);
        v[j][1] = 0;
        for (int i = 0; i < 12; i++)
            a[i][j] = f[i][1];
    }
    mat l = inverse(a);
    e[1] = 1;
    for (int h = 1; h <= ord; h++) {
        advance(h);
        for (int i = 0; i < 12; i++) {
            A r;
            for (int j = 0; j < 12; j++)
                r = r - l[i][j] * f[j][h];
            v[i][h] = r;
        }
        advance(h);
        for (auto eq : f)
            assert(eq[h].zero());
    }
    dual = dual_row(v, f, l);
    intercept = v[1];
    return v[0];
}
J pw(J x, int n) {
    J c = 1;
    while (n) {
        if (n & 1)
            c = c * x;
        n /= 2;
        if (n)
            x = x * x;
    }
    return c;
}
A V(params &b, A f) {
    return (-3) * b.z * dz(f) - 6 * (b.a + inv(k * k)) * da(f);
}

// Verify the change of parameter in the whole bivariate ring through order 9.
// Here g=m(0,0,0)/m(epsilon), so the new parameter is epsilon/g.
using truncation = array<A, 10>;
truncation product(const truncation &a, const truncation &b) {
    truncation c;
    for (int i = 0; i < 10; i++)
        for (int j = 0; j < 10 - i; j++)
            c[i + j] = c[i + j] + a[i] * b[j];
    return c;
}
void composition_check(J dot, J g) {
    truncation F, G, R, U, B, L, D;
    for (int i = 0; i < 10; i++) {
        G[i] = g[i];
        D[i] = dot[i];
    }
    F[0] = recip(G[0]);
    for (int i = 1; i < 10; i++) {
        for (int j = 1; j <= i; j++)
            F[i] = F[i] - G[j] * F[i - j];
        F[i] = F[i] * F[0];
    }
    for (int i = 1; i < 10; i++) {
        U[i] = F[i - 1];
        L[i] = i * F[i];
    }
    L = product(L, G);
    L[0] = L[0] + 1;
    B[0] = 1;
    for (int j = 0; j < 10; j++) {
        D = product(D, G);
        for (int i = j; i < 10; i++)
            R[i] = R[i] + D[j] * B[i];
        B = product(B, U);
    }
    R = product(R, L);
    for (int i = 0; i < 10; i++)
        D[i] = dot[i];
    D = product(D, G);
    for (int i = 0; i < 10; i++)
        assert((R[i] - D[i]).zero());
}

void test(int z, int a, int x, int t, int y, int u) {
    params b(z, a);
    auto v = initial(b, x, t, y, u);
    J s = lift(b, v);
    int st = gates.size();
    // Normalize radical factors at the sample, leaving one common unit out.
    A h = pw(b.a, 4) * pw(1 + 4 * b.a, 5) * pw(b.D, 3);
    h = pw(h * inv(h.c()), mod(-inv(6)));
    A zz = pw(b.z * inv(z), mod(-inv(3)));
    int m = mod(1 + power(s[0].c(), 6));
    // A p-power exceeding the truncation order kills every nilpotent here.
    int exponent = 1, pk = p;
    while (pk <= ord)
        pk *= p;
    while ((exponent * 3 + 1) % pk)
        exponent++;
    J g = pw(J(inv(m)) * (1 + pw(s, 6)), exponent);
    J dot(A(0)), d(A(0));
    for (int i = 0; i <= ord; i++) {
        dot[i] = V(b, s[i]) - s[i] * i;
        d[i] = s[i] * i;
    }
    J weighted = dot * g, U = d * g;
    J shift = J(inv(m) * b.z) * g * g * g;
    vector<J> out{weighted}, aux{U};
    for (int j = 3; j <= ord; j += 3) {
        out.push_back(out.back() * shift);
        aux.push_back(aux.back() * shift);
    }
    for (int i = 0; i <= ord; i++)
        advance(i, st);
    composition_check(dot, g);
    // Check the integrated formula for the nine-term combination.
    A B = (400 * b.a * b.a + 1739 * b.a + 196) * recip(b.a * (1 + 4 * b.a));
    for (int j = 0; j <= ord; j += 3) {
        int r = (h * zz * out[j / 3][j]).top();
        assert(j == 0 || mod(25 * j * r + (h * zz * B * aux[j / 3][j]).top()) == 0);
        cout << r << " ";
    }
    cout << endl;
    for (auto e : labels) {
        int first = gates.size();
        J ds = motion(b, s, intercept, dual, e), w = ds * g;
        vector<J> coeff{w};
        for (int j = 3; j <= ord; j += 3)
            coeff.push_back(coeff.back() * shift);
        for (int i = 0; i <= ord; i++)
            advance(i, first);
        composition_check(ds, g);
        cout << ds[0].c() << " ";
        for (int j = 0; j <= ord; j += 3)
            cout << (h * zz * coeff[j / 3][j]).top() << " ";
        cout << endl;
        gates.resize(first);
    }
}
int main(int argc, char **argv) {
    assert(argc == 2);
    ord = atoi(argv[1]);
    assert(ord >= 9 && ord <= 90);
    labels.resize(26);
    for (auto &e : labels)
        for (auto &i : e) {
            cin >> i;
            assert(cin && i >= 0 && i <= 4);
        }
    int z, a, x, t, y, u;
    while (cin >> z >> a >> x >> t >> y >> u)
        test(z, a, x, t, y, u);
}
