// Exact polynomial reductions at the branch point. See the companion note.
// Each stored vector expresses an equality modulo the input polynomials.
// We need only the indicated consequences, not a complete Groebner basis.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>
#if defined(__AVX512BW__)
#include <immintrin.h>
#endif

using namespace std;
using F = unsigned char;
using Row = vector<F>;
using Matrix = vector<Row>;
constexpr int n = 8, limit = 48;
constexpr int weight[n] = {6,5,4,4,3,2,1,2}; // c,b,a,m,s,d,r,f
constexpr int inverse[5] = {0,1,3,2,4};
struct Term { int coefficient; vector<int> factors; };
using Polynomial = vector<Term>;
vector<Polynomial> equations[limit];

#if defined(__AVX512BW__)
// Optional byte shuffles. Products and sums are table lookups within
// lanes of 16 bytes. The two input bytes are in 0..4, sums in 0..8.
__m512i times5[5], mod5;
void init_tables() {
    F tab[64];
    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < 64; j++) tab[j] = (j%16)*i%5;
        times5[i] = _mm512_loadu_si512(tab);
    }
    for (int j = 0; j < 64; j++) tab[j] = (j%16)%5;
    mod5 = _mm512_loadu_si512(tab);
}
#endif

void add_multiple(F* __restrict a, const F* __restrict b, int size, int k) {
    assert(0 < k && k < 5);
#if defined(__AVX512BW__)
    while (size >= 64) {
        auto x = _mm512_loadu_si512(a), y = _mm512_loadu_si512(b);
        auto z = _mm512_shuffle_epi8(mod5, _mm512_add_epi8(x, _mm512_shuffle_epi8(times5[k], y)));
        _mm512_storeu_si512(a, z);
        a += 64;
        b += 64;
        size -= 64;
    }
#endif
    for (int i = 0; i < size; i++) a[i] = (a[i]+k*b[i])%5;
}

bool filtered;
int dim[limit] = {1}, total[limit] = {1}, offset[limit][n+1], cutoff[limit][n];
Matrix action[limit][n];
int below(int w) { return filtered && w >= 2 ? total[w-2] : 0; }

void read_problem() {
    int kind;
    cin >> kind;
    assert(cin && (kind == 0 || kind == 1));
    filtered = kind;
    for (int w : {7,8,9,10,11,12,13,14,15,17}) {
        int k;
        cin >> k;
        assert(cin && k > 0);
        Polynomial input;
        while (k--) {
            Term t;
            cin >> t.coefficient;
            assert(0 < t.coefficient && t.coefficient < 5);
            int d = 0;
            for (int j = 0; j < n; j++) {
                int x;
                cin >> x;
                assert(cin && 0 <= x && x <= w);
                d += x*weight[j];
                while (x--) t.factors.push_back(j);
            }
            assert(d <= w && (w-d)%2 == 0 && (filtered || d == w));
            input.push_back(move(t));
        }
        equations[w].push_back(move(input));
    }
    cin >> ws;
    assert(cin.eof());
    fill(cutoff[0], cutoff[0]+n, 1);
}

// Free columns of weight w are the new basis. In filtered mode the
// coordinates of the lower weights of the same parity come first.
// action[w][i] expresses x_i times the basis at w-weight[i].
void multiply(int w, int i, const F *x, int len, F* dest, F z=1) {
    assert(w >= weight[i]);
    for (int a = w-weight[i]; a >= 0; a -= 2) {
        const auto &M = action[a+weight[i]][i];
        for (int j = 0; j < dim[a] && below(a)+j < len; j++) {
            int t = x[below(a)+j];
            if (t) add_multiple(dest, M[j].data(), total[a+weight[i]], z*t%5);
        }
        if (!filtered) break;
    }
}

struct Task { int w, index, variable; };
vector<Task> todo[limit];
Matrix lower[2];
int cap = 0, lower_rank[2];

// An equality with no top term is a relation in the old basis.
// Multiplication by the variables gives further such relations.
void record(int w, F *v) {
    if (!filtered || w < 0) return;
    auto &T = lower[w%2];
    for (int i = total[w]-1; i >= 0; i--) if (v[i]) {
        if (T[i].empty()) {
            int k = inverse[v[i]];
            T[i].resize(i+1);
            for (int j = 0; j <= i; j++) T[i][j] = v[j]*k%5;
            lower_rank[w%2]++;
            while (i < below(w)) w -= 2;
            for (int j = 0; j < n; j++) {
                int next = max(w+weight[j], cap);
                assert(next < limit);
                todo[next].push_back({w,i,j});
            }
            return;
        }
        add_multiple(v, T[i].data(), i+1, 5-v[i]);
    }
}

void propagate(int w) {
    if (!filtered || w < 0) return;
    cap = w;
    while (!todo[cap].empty()) {
        auto [a,i,j] = todo[cap].back();
        todo[cap].pop_back();
        const auto &v = lower[a%2][i];
        int b = a+weight[j];
        assert(b <= cap);
        Row p(total[b]);
        multiply(b, j, v.data(), v.size(), p.data());
        record(b, p.data());
        if (w == 29 && lower_rank[1] == total[w]) break;
    }
    cap++;
}

Row input_row(int w, const Polynomial &G) {
    int m = offset[w][n];
    Row q(m+below(w));
    for (const auto &t : G) {
        int d = 0;
        Row p{1};
        for (int i : t.factors) {
            d += weight[i];
            if (d == w) {
                int a = d-weight[i];
                add_multiple(q.data()+offset[w][i], p.data()+below(a), dim[a], t.coefficient);
                if (below(a)) multiply(w-2, i, p.data(), below(a), q.data()+m, t.coefficient);
            } else {
                Row y(total[d]);
                multiply(d, i, p.data(), p.size(), y.data());
                p = move(y);
            }
        }
        if (d < w) add_multiple(q.data()+m, p.data(), p.size(), t.coefficient);
    }
    return q;
}

void step(int w) {
    for (int i = 0; i < n; i++)
        offset[w][i+1] = offset[w][i]+(weight[i] <= w ? dim[w-weight[i]] : 0);
    const int m = offset[w][n], len = m+below(w);
    Matrix T(m);
    int rank = 0;
    auto submit = [&](Row &p) {
        for (int j = 0; j < m; j++) if (p[j]) {
            if (T[j].empty()) {
                int a = inverse[p[j]];
                if (a != 1) for (int i = j; i < len; i++) p[i] = p[i]*a%5;
                T[j] = move(p);
                rank++;
                return;
            }
            add_multiple(p.data()+j, T[j].data()+j, len-j, 5-p[j]);
        }
        record(w-2, p.data()+m);
    };
    for (auto &G : equations[w]) {
        Row p = input_row(w, G);
        submit(p);
    }
    // Use a subset of the commutators x_i(x_j B)-x_j(x_i B).
    // For speed omit B whose chosen first factor has index above j.
    for (int i = 0; i < n; i++) for (int j = n-1; j > i; j--) {
        int a = w-weight[i], b = w-weight[j], c = a-weight[j];
        if (c < 0) continue;
        for (int k = 0; k < cutoff[c][j]; k++) {
            Row p(len);
            const auto &x = action[a][j][k], &y = action[b][i][k];
            copy(x.begin()+below(a), x.end(), p.begin()+offset[w][i]);
            if (below(a)) multiply(w-2, i, x.data(), below(a), p.data()+m);
            if (below(b)) multiply(w-2, j, y.data(), below(b), p.data()+m, 4);
            for (int l = 0; l < dim[b]; l++) p[offset[w][j]+l] = (5-y[l+below(b)])%5;
            submit(p);
        }
    }

    int d = dim[w] = m-rank, pos = d, taken = 0;
    for (int i = 0; i < n; i++) {
        for (int k = offset[w][i]; k < offset[w][i+1]; k++) if (T[k].empty()) taken++;
        cutoff[w][i] = taken;
    }
    int h = total[w] = below(w)+d;
    if (filtered) lower[w%2].resize(h);
    Matrix normal(m, Row(h));
    for (int i = m-1; i >= 0; i--) {
        if (T[i].empty()) {
            normal[i][below(w)+--pos] = 1;
            continue;
        }
        for (int l = 0; l < below(w); l++) normal[i][l] = (5-T[i][m+l])%5;
        for (int j = i+1; j < m; j++) if (T[i][j])
            add_multiple(normal[i].data(), normal[j].data(), h, 5-T[i][j]);
    }
    assert(pos == 0);
    for (int i = 0; i < n; i++) for (int k = offset[w][i]; k < offset[w][i+1]; k++)
        action[w][i].push_back(move(normal[k]));
    propagate(w-2);
}

void homogeneous_test() {
    for (int w = 1; w <= 39; w++) step(w);
    // The last variable is f. Every surviving column is a multiple of
    // f from weight 30 onward in this range. At f=1 identify the bases
    // of weights 32,33 with the later bases of the same parity.
    for (int w = 30; w <= 39; w++) assert(!cutoff[w][n-2]);
    for (int w = 34; w <= 39; w++) {
        assert(dim[w] == dim[w-2] && dim[w] == (w%2 ? 518 : 587));
        auto &M = action[w][n-1];
        for (int i = 0; i < dim[w]; i++) {
            Row unit(dim[w]);
            unit[i] = 1;
            assert(M[i] == unit);
        }
    }
    Row one{1};
    for (int w = 2; w <= 32; w += 2) {
        Row p(dim[w]);
        multiply(w, n-1, one.data(), one.size(), p.data());
        one = move(p);
    }
    // c^8, b^5, a^8, s^15 vanish at f=1.
    for (auto [i,k] : vector<pair<int,int>>{{0,8},{1,5},{2,8},{4,15}}) {
        Row p = one;
        int w = 32;
        while (k--) {
            w += weight[i];
            Row v(dim[w]);
            multiply(w, i, p.data(), p.size(), v.data());
            p = move(v);
            w = 32+w%2;
        }
        assert(all_of(p.begin(), p.end(), [](F x){return !x;}));
    }
    cout << "Top form verified at f=0 and f=1." << endl;
}

int main() {
#if defined(__AVX512BW__)
    init_tables();
#endif
    read_problem();
    if (!filtered) homogeneous_test();
    else {
        lower[0].resize(1);
        for (int w = 1; w <= 31; w++) step(w);
        assert(total[29] == 4932 && lower_rank[1] == total[29]);
        for (int i = 0; i < total[29]; i++)
            assert(int(lower[1][i].size()) == i+1 && lower[1][i].back() == 1);
        cout << "At lambda=1 all 4932 odd coordinates through weight 29 vanish." << endl;
    }
}
