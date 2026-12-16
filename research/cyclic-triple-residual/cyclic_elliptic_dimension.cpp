// Partial leading ideal calculation for cyclic-elliptic-compatibility.md.
// Input from cyclic_elliptic_compatibility.py. Every output monomial
// leads a nonzero element of the input ideal. Completeness is unnecessary.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

using namespace std;
constexpr int vars = 8, limit = 15;
using Exponent = array<int, vars>;
using Term = pair<int, int>;  // monomial number, residue
using Polynomial = vector<Term>;
constexpr int inverse[] = {0, 1, 3, 2, 4};

int choose[limit + vars + 1][vars + 1];
vector<Exponent> monomials;
vector<Polynomial> multiples;
vector<Polynomial> basis;

// Increasing graded reverse lexicographic order. At a fixed degree,
// list larger exponents of the last variable first, then recurse.
int index_of(const Exponent &a) {
    int degree = 0, id = 0;
    for (int j = 0; j < vars; ++j) {
        assert(a[j] >= 0);
        degree += a[j];
        assert(degree <= limit);
        id += choose[degree + j][j + 1];
    }
    return id;
}

void list_degree(Exponent a, int j, int degree) {
    if (j == 0) {
        a[0] = degree;
        assert(index_of(a) == int(monomials.size()));
        monomials.push_back(a);
        return;
    }
    for (int i = degree; i >= 0; --i) {
        a[j] = i;
        list_degree(a, j - 1, degree - i);
    }
}

bool divides_term(const Exponent &a, const Exponent &b) {
    for (int j = 0; j < vars; ++j)
        if (a[j] > b[j]) return false;
    return true;
}

int lead(int i) { return basis[i].front().first; }

// Multiply a monic polynomial by the monomial moving its leading
// term to the specified multiple. All indices are checked.
Polynomial shifted(int i, int target) {
    Exponent change = monomials[target];
    for (int j = 0; j < vars; ++j) {
        change[j] -= monomials[lead(i)][j];
        assert(change[j] >= 0);
    }
    Polynomial out;
    out.reserve(basis[i].size());
    for (auto [id, c] : basis[i]) {
        auto a = monomials[id];
        for (int j = 0; j < vars; ++j) a[j] += change[j];
        int t = index_of(a);
        assert(out.empty() ? (t == target && c == 1) : t < out.back().first);
        out.emplace_back(t, c);
    }
    return out;
}

void add(vector<int> &v, const Polynomial &p, int scalar) {
    for (auto [k, c] : p) v[k] += scalar*c;
}

Polynomial reduce(vector<int> &v) {
    Polynomial out;
    // At most 16 per addition per coefficient, at most one subtraction
    // per monomial. Even the entire degree-15 list fits in signed int.
    for (int k = int(v.size()) - 1; k >= 0; --k) {
        int b = v[k] % 5;
        if (!b) continue;
        auto &p = multiples[k];
        if (p.empty()) {
            for (int j = 0; j < int(basis.size()); ++j) {
                if (divides_term(monomials[lead(j)], monomials[k])) {
                    p = shifted(j, k);
                    break;
                }
            }
        }
        if (p.empty()) out.emplace_back(k, b);
        else {
            add(v, p, 5 - b);
            assert(v[k] % 5 == 0);
        }
    }
    if (!out.empty()) {
        int t = inverse[out.front().second];
        for (auto &term : out) term.second = term.second*t % 5;
    }
    return out;
}

set<tuple<int, int, int>> pending;
set<pair<int, int>> seen;

void insert_row(vector<int> &v) {
    auto p = reduce(v);
    if (p.empty()) return;
    int k = int(basis.size());
    auto a = monomials[p.front().first];
    for (int i = 0; i < k; ++i) {
        Exponent lcm{};
        int degree = 0;
        bool coprime = true;
        for (int j = 0; j < vars; ++j) {
            int e = monomials[lead(i)][j];
            if (a[j] && e) coprime = false;
            lcm[j] = max(a[j], e);
            degree += lcm[j];
        }
        if (coprime) seen.emplace(i, k);
        else if (degree <= limit) pending.emplace(index_of(lcm), i, k);
    }
    basis.push_back(move(p));
    for (int e : a) cout << e << ' ';
    cout << '\n';
}

int main() {
    for (int i = 0; i <= limit + vars; ++i) {
        choose[i][0] = 1;
        if (i) for (int j = 1; j <= vars; ++j)
            choose[i][j] = choose[i-1][j-1] + choose[i-1][j];
    }
    for (int d = 0; d <= limit; ++d) list_degree({}, vars-1, d);
    multiples.resize(monomials.size());
    int inputs;
    cin >> inputs;
    assert(cin && (inputs == 7 || inputs == 8));
    for (int i = 0; i < inputs; ++i) {
        int n;
        cin >> n;
        assert(cin && 0 < n && n < 100);
        vector<int> v;
        for (int j = 0; j < n; ++j) {
            int c;
            Exponent a;
            cin >> c;
            for (int &e : a) cin >> e;
            assert(cin && 0 < c && c < 5);
            int k = index_of(a);
            if (int(v.size()) <= k) v.resize(k+1);
            v[k] += c;
        }
        insert_row(v);
    }
    // Pair selection only controls which consequences we try to find.
    while (!pending.empty() && basis.size() < 544) {
        auto [m, i, j] = *pending.begin();
        pending.erase(pending.begin());
        bool skip = false;
        for (int k = 0; k < int(basis.size()); ++k) {
            if (k == i || k == j) continue;
            if (divides_term(monomials[lead(k)], monomials[m]) &&
                seen.count(minmax(i, k)) && seen.count(minmax(j, k))) {
                skip = true;
                break;
            }
        }
        seen.emplace(i, j);
        if (skip) continue;
        vector<int> v(m+1);
        add(v, shifted(i, m), 1);
        add(v, shifted(j, m), 4);
        assert(v[m] % 5 == 0);
        insert_row(v);
    }
}
