// Polynomial consequences for all nonzero branch values.
// See cyclic-elliptic-triple-values.md. All operations are over F_5.
// The inputs are ten polynomials followed by the powers to check.
#include <algorithm>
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
constexpr int max_n = 7, limit = 28;
int n, weight[max_n];
constexpr int inverse[5] = {0,1,3,2,4};
struct Term { int coefficient; vector<int> factors; };
using Polynomial = vector<Term>;
vector<Polynomial> equations[limit+1];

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


void scale(Row &v, int k) {
    assert(0 < k && k < 5);
    if (k != 1) for (auto &a : v) a = a*k%5;
}
void strip(Row &v) {
    while (!v.empty() && !v.back()) v.pop_back();
}
void read_problem() {
    int count;
    cin >> n >> count;
    assert(cin && 5 <= n && n <= max_n && count == 10);
    for (int i = 0; i < n; i++) {
        cin >> weight[i];
        assert(cin && 0 < weight[i] && weight[i] <= 6);
    }
    while (count--) {
        int size, w = 0;
        cin >> size;
        assert(cin && size > 0);
        Polynomial G;
        while (size--) {
            Term t;
            cin >> t.coefficient;
            assert(cin && 0 < t.coefficient && t.coefficient < 5);
            int d = 0;
            for (int i = 0; i < n; i++) {
                int k;
                cin >> k;
                assert(cin && 0 <= k && k <= limit);
                d += weight[i]*k;
                while (k--) t.factors.push_back(i);
            }
            w = max(d,w);
            G.push_back(move(t));
        }
        assert(0 < w && w <= limit);
        equations[w].push_back(move(G));
    }
}

// Each column represents a monomial, initially just 1. For choosing
// commutations it suffices to keep the smallest variable index in it.
// [first[w], past[w]) indexes the columns of weight w.
struct Column { int degree, smallest; };
vector<Column> basis{{0,max_n}};
int first[limit+1], past[limit+1] = {1};
Matrix action[max_n]; // action[i][a] expresses x_i times column a

void multiply(int i, const Row &v, Row &dest, int factor=1) {
    assert(v.size() <= action[i].size());
    for (int j = int(v.size())-1; j >= 0; j--) if (v[j]) {
        const auto &r = action[i][j];
        assert(r.size() <= dest.size());
        add_multiple(dest.data(), r.data(), r.size(), v[j]*factor%5);
    }
}

// A new relation entirely within the existing columns may kill a
// column in a lower weight. Keep the last nonzero entry as the pivot.
Matrix relations;
vector<int> pivots;
void record(Row &p) {
    assert(p.size() <= relations.size());
    for (int j = int(p.size())-1; j >= 0; j--) if (p[j]) {
        if (relations[j].empty()) {
            p.resize(j+1);
            scale(p, inverse[p[j]]);
            relations[j] = move(p);
            pivots.push_back(j);
            return;
        }
        add_multiple(p.data(), relations[j].data(), j+1, 5-p[j]);
    }
}

void compress(int w) {
    if (pivots.empty()) return;
    // Propagate every new relation by each available multiplication.
    for (size_t k = 0; k < pivots.size(); k++) {
        int j = pivots[k], d = basis[j].degree;
        for (int i = 0; i < n; i++) if (weight[i]+d <= w) {
            Row q(past[weight[i]+d]);
            multiply(i, relations[j], q);
            record(q);
        }
    }
    assert(relations[0].empty());
    sort(pivots.begin(), pivots.end());
    vector<int> keep;
    for (int j = 0; j < past[w]; j++)
        if (relations[j].empty()) keep.push_back(j);

    // Substitute the triangular relations in every surviving product.
    for (int i = 0; i < n; i++) {
        auto &M = action[i];
        int taken = 0;
        for (int j : keep) {
            if (j >= int(M.size())) break;
            auto &p = M[j];
            if (int(p.size()) > pivots[0]) {
                for (int k = int(p.size())-1; k >= pivots[0]; k--)
                    if (p[k] && !relations[k].empty())
                        add_multiple(p.data(), relations[k].data(), k+1, 5-p[k]);
                int z = 0;
                for (int h : keep) {
                    if (h >= int(p.size())) break;
                    p[z++] = p[h];
                }
                p.resize(z);
                strip(p);
            }
            if (j != taken) M[taken] = move(p);
            taken++;
        }
        M.resize(taken);
    }
    int taken = 0;
    for (int j : keep) basis[taken++] = basis[j];
    basis.resize(taken);
    for (int d = 0; d <= w; d++) {
        past[d] -= lower_bound(pivots.begin(), pivots.end(), past[d])-pivots.begin();
        first[d] = d ? past[d-1] : 0;
    }
    pivots.clear();
    relations.clear();
}

void step(int w) {
    const int b = first[w] = past[w-1];
    int offset[max_n+1] = {};
    for (int i = 0; i < n; i++) {
        int a = w-weight[i];
        offset[i+1] = offset[i]+(a >= 0 ? past[a]-first[a] : 0);
    }
    // Append the products x_i times old columns of weight w-weight[i].
    const int m = offset[n];
    Matrix T(m);
    relations.resize(b);
    auto submit = [&](Row &p) {
        for (int j = m-1; j >= 0; j--) if (p[b+j]) {
            if (T[j].empty()) {
                p.resize(b+j+1);
                scale(p, inverse[p[b+j]]);
                T[j] = move(p);
                return;
            }
            add_multiple(p.data(), T[j].data(), b+j+1, 5-p[b+j]);
        }
        p.resize(b);
        record(p);
    };
    auto product = [&](int i, const Row &v, Row &p, int c) {
        int a = w-weight[i];
        assert(a >= 0 && int(v.size()) <= past[a]);
        for (int j = int(v.size())-1; j >= 0; j--) if (v[j]) {
            if (j >= first[a]) {
                int h = b+offset[i]+j-first[a];
                p[h] = (p[h]+v[j]*c)%5;
            } else {
                assert(j < int(action[i].size()));
                const auto &r = action[i][j];
                assert(int(r.size()) <= b);
                add_multiple(p.data(), r.data(), r.size(), v[j]*c%5);
            }
        }
    };
    // Only identities are needed. A subset of commutations suffices.
    for (int i = n-1; i >= 0; i--) for (int j = 0; j < i; j++) {
        int d = w-weight[i]-weight[j];
        if (d < 0) continue;
        for (int k = first[d]; k < past[d]; k++) {
            if (basis[k].smallest < j) continue;
            Row p(b+m);
            product(i, action[j].at(k), p, 1);
            product(j, action[i].at(k), p, 4);
            submit(p);
        }
    }
    for (const auto &G : equations[w]) {
        Row p(b+m);
        for (const auto &t : G) {
            Row v{1};
            int d = 0;
            for (int i : t.factors) {
                d += weight[i];
                if (d == w) product(i, v, p, t.coefficient);
                else {
                    Row q(past[d]);
                    multiply(i, v, q);
                    v = move(q);
                }
            }
            if (d < w) add_multiple(p.data(), v.data(), v.size(), t.coefficient);
        }
        submit(p);
    }
    for (int i = 0; i < n; i++)
        for (int k = offset[i]; k < offset[i+1]; k++) if (T[k].empty()) {
            auto old = basis[first[w-weight[i]]+k-offset[i]];
            basis.push_back({w, min(i,old.smallest)});
        }
    const int h = past[w] = basis.size();
    relations.resize(h);
    Matrix normal(m);
    int cur = b;
    for (int k = 0; k < m; k++) {
        auto &v = normal[k];
        v.resize(h);
        if (T[k].empty()) {
            v[cur++] = 1;
            v.resize(cur);
        } else {
            const auto &q = T[k];
            for (int j = 0; j < b; j++) v[j] = (5-q[j])%5;
            for (int j = 0; j < k; j++) if (q[b+j])
                add_multiple(v.data(), normal[j].data(), normal[j].size(), 5-q[b+j]);
            strip(v);
        }
    }
    assert(cur == h);
    for (int i = 0; i < n; i++) {
        if (w >= weight[i]) assert(int(action[i].size()) == first[w-weight[i]]);
        for (int k = offset[i]; k < offset[i+1]; k++) action[i].push_back(move(normal[k]));
    }
    compress(w);
}

// For t != value, any relation (t-value)*p=0 gives p=0. Eliminate
// on the products, tracking their preimages in the trailing block.
int cancel_factor(int w, int value) {
    int i = n-1, h = past[w], count = action[i].size();
    assert(weight[i] == 1 && count == past[w-1] && (value == 0 || value == 3));
    Matrix T(h);
    relations.resize(h);
    for (int j = 0; j < count; j++) {
        Row q = action[i][j];
        assert(int(q.size()) <= past[basis[j].degree+1]);
        q.resize(h+j+1);
        q[j] = (q[j]+5-value)%5;
        q[h+j] = 1;
        bool pivot = false;
        for (int l = past[basis[j].degree+1]-1; l >= 0; l--) if (q[l]) {
            if (T[l].empty()) {
                scale(q, inverse[q[l]]);
                T[l] = move(q);
                pivot = true;
                break;
            }
            add_multiple(q.data(), T[l].data(), T[l].size(), 5-q[l]);
        }
        if (!pivot) {
            assert(all_of(q.begin(), q.begin()+h, [](F x){return !x;}));
            Row v(q.begin()+h, q.end());
            record(v);
        }
    }
    compress(w);
    return h-past[w];
}

int main() {
#if defined(__AVX512BW__)
    init_tables();
#endif
    read_problem();
    const bool parameter = weight[n-1] == 1;
    for (int w = 1; w <= limit; w++) {
        step(w);
        if (parameter && w >= (n == 7 ? 18 : 16)) {
            for (;;) {
                int a = cancel_factor(w, 3);
                int b = cancel_factor(w, 0);
                if (!a && !b) break;
            }
        }
    }
    int count;
    cin >> count;
    assert(cin && count > 0);
    for (int k = 0; k < count; k++) {
        int i, value, power;
        cin >> i >> value >> power;
        assert(cin && 0 <= i && i < n && 0 <= value && value < 5 && power > 0);
        Row v{1};
        for (int j = 0; j < power; j++) {
            Row q(past[limit]);
            multiply(i, v, q);
            if (value) add_multiple(q.data(), v.data(), v.size(), 5-value);
            strip(q);
            v = move(q);
        }
        assert(v.empty());
    }
    cin >> ws;
    assert(cin.eof());
    cout << "Verified " << count << " powers in " << past[limit] << " columns." << endl;
}
