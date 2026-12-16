// Degree-seven consequences over F_5 for cyclic-elliptic-separate.md.
// Only three operations create equations: linear combinations, multiplication
// by a variable, and exact division by a specified nonzero coordinate.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

using namespace std;
#if defined(TOTAL)
constexpr int n = 8, limit = 6;
#elif defined(REPEATED)
constexpr int n = 7, limit = 7;
#else
constexpr int n = 9, limit = 7;
#endif
using Exp = array<int, n>;
using Term = pair<int, int>;  // monomial number, coefficient in 1..4
using Row = vector<Term>;

constexpr int inv[] = {0, 1, 3, 2, 4};
int binom[limit+n+1][n+1];
vector<Exp> exponents, quotient, product;
vector<Row> rows;
vector<int> work;
vector<int> tried;
int rank_found = 0;

// Increasing graded reverse lexicographic order, checked on enumeration.
int id(const Exp &a) {
    int index = 0, degree = 0;
    for (int j = 0; j < n; ++j) {
        assert(a[j] >= 0);
        degree += a[j];
        assert(degree <= limit);
        index += binom[degree+j][j+1];
    }
    return index;
}

void enumerate(Exp a, int j, int degree) {
    if (j == 0) {
        a[0] = degree;
        assert(id(a) == int(exponents.size()));
        exponents.push_back(a);
        return;
    }
    for (int i = degree; i >= 0; --i) {
        a[j] = i;
        enumerate(a, j-1, degree-i);
    }
}

void extend(int degree) {
    int start = int(exponents.size());
    enumerate({}, n-1, degree);
    int count = int(exponents.size());
    rows.resize(count);
    work.resize(count);
    quotient.resize(count);
    product.resize(count);
    tried.resize(count);
    for (int k = start; k < count; ++k) {
        Exp a = exponents[k];
        for (int j = 0; j < n; ++j) {
            product[k][j] = quotient[k][j] = -1;
            if (a[j] == 0) continue;
            --a[j];
            int p = id(a);
            ++a[j];
            assert(p < start && product[p][j] == -1);
            quotient[k][j] = p;
            product[p][j] = k;
        }
    }
}

// The accumulator starts at zero. Each reduction visits at most 11440
// distinct pivots, with at most 4*4 added per entry per pivot.
void add(const Row &p, int c) {
    assert(!p.empty() && 1 <= c && c <= 4);
    for (auto [u, v] : p) work[u] += c*v;
}

bool pivot(int k) { return k >= 0 && !rows[k].empty(); }

void install(Row &&p) {
    int k = p.front().first;
    assert(!pivot(k));
    int scale = inv[p.front().second];
    for (auto &term : p) term.second = term.second*scale % 5;
    rows[k] = move(p);
    ++rank_found;
}

void insert_row(Row &&f) {
    int k = f.front().first;
    if (!pivot(k)) {
        install(move(f));
        return;
    }
    fill_n(work.data(), k+1, 0);
    add(f, 1);
    for (; k >= 0; --k) {
        int v = work[k] % 5;
        if (!v) continue;
        if (!pivot(k)) break;
        add(rows[k], 5-v);
        assert(work[k] % 5 == 0);
    }
    if (k < 0) return;
    Row out;
    for (int j = k; j >= 0; --j)
        if (work[j] % 5) out.emplace_back(j, work[j] % 5);
    install(move(out));
}

// The selection of shifts is only a speed heuristic. Missing a relation
// cannot invalidate the final test, which inspects actual leading terms.
void shifts() {
    int before;
    do {
        before = rank_found;
        for (int m = 1; m < int(rows.size()); ++m) {
            int mask = tried[m];
            for (int i = 0; i < n; ++i) {
                int p = quotient[m][i];
                if (!pivot(p) || (mask >> i & 1)) continue;
                bool skip = false;
                for (int j = 0; j < n; ++j)
                    if ((mask >> j & 1) && pivot(quotient[p][j])) skip = true;
                mask |= 1 << i;
                if (skip) continue;
                Row f;
                f.reserve(rows[p].size());
                for (auto [u, c] : rows[p]) {
                    int v = product[u][i];
                    assert(v >= 0 && (f.empty() ? v == m : v < f.back().first));
                    f.emplace_back(v, c);
                }
                insert_row(move(f));
            }
            tried[m] = mask;
        }
    } while (before != rank_found);
}

// Project to terms not divisible by variable i. During elimination keep
// the full polynomials, so a zero projection gives an exact quotient.
void divide_rows(int i) {
    assert(i == n-1 || i == n-2);  // c and either a or t, or just a for TOTAL
    vector<int> keep, list;
    vector<Row> extra(rows.size()), quotients;
    for (int k = 0; k < int(rows.size()); ++k) {
        int p = quotient[k][i];
        if (p < 0) keep.push_back(k);
        else if (!pivot(p) && pivot(k)) list.push_back(k);
    }
    for (int k : list) {
        fill_n(work.data(), k+1, 0);
        add(rows[k], 1);
        int u = -1;
        auto end = upper_bound(keep.begin(), keep.end(), k);
        while (end != keep.begin()) {
            int j = *--end, c = work[j] % 5;
            if (!c) continue;
            if (pivot(j)) add(rows[j], 5-c);
            else if (!extra[j].empty()) {
                assert(extra[j].front().first <= k);
                add(extra[j], 5-c);
            } else {
                u = j;
                break;
            }
            assert(work[j] % 5 == 0);
        }
        if (u >= 0) {
            int scale = inv[work[u] % 5];
            for (int j = k; j >= 0; --j)
                if (work[j] % 5) extra[u].emplace_back(j, work[j] % 5 * scale % 5);
        } else {
            Row f;
            for (int j = k; j >= 0; --j) {
                if (!(work[j] % 5)) continue;
                int p = quotient[j][i];
                assert(p >= 0 && product[p][i] == j);
                assert(f.empty() || p < f.back().first);
                f.emplace_back(p, work[j] % 5);
            }
            if (!f.empty()) quotients.push_back(move(f));
        }
    }
    for (auto &f : quotients) insert_row(move(f));
}

int main() {
    for (int i = 0; i <= limit+n; ++i) {
        binom[i][0] = 1;
        if (i) for (int j = 1; j <= n; ++j)
            binom[i][j] = binom[i-1][j-1] + binom[i-1][j];
    }
    int m;
    cin >> m;
    assert(cin && m == (n == 7 ? 7 : 11));
    vector<vector<Row>> inputs(limit+1);
    for (int i = 0; i < m; ++i) {
        int count;
        cin >> count;
        assert(cin && count > 0);
        Row f;
        int degree = 0;
        while (count--) {
            int c;
            Exp e;
            cin >> c;
            int d = 0;
            for (int &j : e) {
                cin >> j;
                d += j;
            }
            assert(cin && c > 0 && c < 5);
            degree = max(degree, d);
            f.emplace_back(id(e), c);
        }
        sort(f.rbegin(), f.rend());
        for (size_t j = 1; j < f.size(); ++j) assert(f[j-1].first > f[j].first);
        inputs.at(degree).push_back(move(f));
    }
    for (int d = 0; d <= limit; ++d) {
        extend(d);
        for (auto &f : inputs[d]) insert_row(move(f));
        for (;;) {
            shifts();
            int before = rank_found;
            divide_rows(n-1);
            if (n != 8) divide_rows(n-2);
            if (before == rank_found) break;
        }
        cout << d << ' ' << rank_found << ' ' << rows.size()-rank_found << endl;
    }
    assert(rows.size() == (n == 9 ? 11440 : n == 8 ? 3003 : 3432));
    if (n == 8) assert(pivot(0));
    for (int k = 0; k < int(rows.size()); ++k) {
        if (pivot(k)) continue;
        int d = 0;
        for (int e : exponents[k]) d += e;
        assert(d <= limit-2);
    }
}
