// Test pure-power membership in graded Macaulay row spaces over the selected prime field.
#include <algorithm>
#include <array>
#include <iostream>
#include <utility>
#include <vector>

namespace {
int prime;  // Set to 101 or 103 before constructing a row space.
using Weight = std::array<int, 3>;
using Term = std::pair<int, int>;
using Row = std::vector<Term>;
using Monomial = std::array<int, 4>;
struct QuadTerm { int i, j, coefficient; };
struct Quadric { Weight weight; std::vector<QuadTerm> terms; };

Weight add(Weight a, const Weight& b) {
    for (int i = 0; i < 3; ++i) a[i] = (a[i] + b[i]) % (i == 2 ? 2 : 3);
    return a;
}

int key(Monomial m) {
    // Indices 0 through 119 and a padding marker fit in seven bits.
    std::sort(m.begin(), m.end());
    int value = 0;
    for (int i : m) value = 128 * value + i;
    return value;
}

class RowSpace {
    std::vector<Row> basis;
    std::vector<int> work;
    std::array<int, 104> inverse{};
public:
    explicit RowSpace(int width) : basis(width), work(width) {
        inverse[1] = 1;
        for (int i = 2; i < prime; ++i)
            inverse[i] = prime - (prime / i) * inverse[prime % i] % prime;
    }
    bool reduce(const Row& row, bool insert) {
        std::fill(work.begin(), work.end(), 0);
        for (auto [col, value] : row) work[col] = value;
        for (int j = row.front().first; j < static_cast<int>(work.size()); ++j) {
            if (!work[j]) continue;
            const int pivot = work[j];
            if (basis[j].empty()) {
                if (insert) {
                    for (int k = j; k < static_cast<int>(work.size()); ++k)
                        if (work[k]) basis[j].emplace_back(k, work[k] * inverse[pivot] % prime);
                }
                return false;
            }
            for (auto [k, value] : basis[j])
                work[k] = (work[k] + (prime - pivot) * value) % prime;
        }
        return true;
    }
};

std::vector<int> powers(int degree, const std::vector<bool>& active,
                        const std::vector<Weight>& weights, const std::vector<Quadric>& quadrics) {
    constexpr int pad = 127;
    std::vector<int> ids, killed;
    for (int i = 0; i < static_cast<int>(active.size()); ++i) if (active[i]) ids.push_back(i);
    std::vector<std::pair<int,int>> multipliers;
    if (degree == 2) multipliers.emplace_back(pad, pad);
    if (degree == 3) for (int i : ids) multipliers.emplace_back(i, pad);
    if (degree == 4) for (int i : ids) for (int j : ids) if (i <= j) multipliers.emplace_back(i, j);
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) for (int c = 0; c < 2; ++c) {
        const Weight block{a,b,c};
        std::vector<Term> targets;
        std::vector<int> keys;
        for (int i : ids) {
            Weight weight{}; Monomial m{pad,pad,pad,pad};
            for (int d = 0; d < degree; ++d) { weight = add(weight, weights[i]); m[d] = i; }
            if (weight == block) { keys.push_back(key(m)); targets.emplace_back(i, key(m)); }
        }
        if (targets.empty()) continue;
        std::vector<Row> rows;
        for (auto [k,l] : multipliers) {
            Weight offset{};
            if (k != pad) offset = add(offset, weights[k]);
            if (l != pad) offset = add(offset, weights[l]);
            for (const auto& f : quadrics) {
                if (add(f.weight, offset) != block) continue;
                Row row;
                for (auto [i,j,v] : f.terms) if (active[i] && active[j]) {
                    int monomial = key({i,j,k,l});
                    row.emplace_back(monomial, v); keys.push_back(monomial);
                }
                if (!row.empty()) rows.push_back(std::move(row));
            }
        }
        std::sort(keys.begin(), keys.end());
        keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
        auto column = [&](int m) { return static_cast<int>(std::lower_bound(keys.begin(), keys.end(), m) - keys.begin()); };
        for (auto& row : rows) {
            for (auto& term : row) term.first = column(term.first);
            std::sort(row.begin(), row.end());
        }
        std::stable_sort(rows.begin(), rows.end(), [](const Row& x, const Row& y) { return x.size() < y.size(); });
        RowSpace space(static_cast<int>(keys.size()));
        for (const auto& row : rows) space.reduce(row, true);
        for (auto [i,m] : targets) if (space.reduce({{column(m),1}}, false)) killed.push_back(i);
    }
    return killed;
}
}

int main() {
    int n, count;
    if (!(std::cin >> prime >> n >> count) || (prime != 101 && prime != 103) || n != 120 || count != 921) return 1;
    std::vector<Weight> weights(n);
    for (auto& w : weights) std::cin >> w[0] >> w[1] >> w[2];
    std::vector<Quadric> quadrics(count);
    for (auto& f : quadrics) {
        int length; std::cin >> length;
        if (length <= 0) return 1;
        f.terms.resize(length);
        for (auto& term : f.terms) {
            std::cin >> term.i >> term.j >> term.coefficient;
            if (term.i < 0 || term.i > term.j || term.j >= n || term.coefficient <= 0 || term.coefficient >= prime) return 1;
        }
        f.weight = add(weights[f.terms[0].i], weights[f.terms[0].j]);
        for (auto [i,j,v] : f.terms) if (add(weights[i],weights[j]) != f.weight) return 1;
    }
    if (!std::cin) return 1;
    std::vector<bool> active(n,true);
    for (;;) {
        std::vector<int> killed;
        for (int degree : {2,3,4}) {
            // Quartics are needed only after the quadratic and cubic passes reach 32 variables.
            if (degree == 4 && std::count(active.begin(),active.end(),true) > 32) break;
            killed = powers(degree, active, weights, quadrics);
            if (!killed.empty()) {
                std::cout << "degree " << degree << " removes " << killed.size() << '\n';
                break;
            }
        }
        if (killed.empty()) break;
        for (int i : killed) active[i] = false;
    }
    std::cout << "survivors";
    for (int i = 0; i < n; ++i) if (active[i]) std::cout << ' ' << i;
    std::cout << '\n';
}
