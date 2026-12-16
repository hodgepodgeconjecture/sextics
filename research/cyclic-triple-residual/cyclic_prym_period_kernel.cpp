// Factorial-normalized volume coefficients along a period-coordinate line.
// Prepared with OpenAI Codex assistance.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <vector>

using Label = std::array<int, 6>;
#ifdef MIDDLE_LAYER
constexpr int order = 121;
constexpr int layer = 12;
constexpr int width = 161;
#else
constexpr int order = 28;
constexpr int layer = 18;
constexpr int width = 67;
#endif
using Period = std::array<int, width>;
using Stored = std::array<unsigned char, width>;
using Velocity = std::array<int, 41>;

struct Transition {
    int target, source, coefficient;
};

struct Equation {
    int lower = -1;
    int multiple = 0;
    std::vector<Transition> terms;
};

int inverse(int a, int p) {
    for (int x = 1; x < p; ++x) if (a*x % p == 1) return x;
    assert(false);
    return -1;
}

int main() {
    int p, count, reverse;
    std::cin >> p >> count >> reverse;
    assert(count == 10942);
    if (layer == 12) assert(p == 127 || p == 131);
    else assert(p == 101 || p == 109);
    assert(reverse == 0 || reverse == 1);
    std::map<Label, int> index;
    std::vector<Label> labels(count), first;
    std::vector<int> box, outside, degrees(count);
    for (int i = 0; i < count; ++i) {
        auto& m = labels[i];
        for (int& k : m) {
            std::cin >> k;
            assert(std::cin && 0 <= k && k <= 24);
            degrees[i] += k;
        }
        assert(!index.count(m));
        index[m] = i;
        if (*std::max_element(m.begin(), m.end()) <= 4) {
            box.push_back(i);
            if (degrees[i] == 6) first.push_back(m);
        } else {
            outside.push_back(i);
        }
    }
    assert(box.front() == 0 && !degrees[0] && first.size() == 41 && box.size() == 188);
    std::vector<std::vector<Stored>> r(count, std::vector<Stored>(order+1));
    std::vector<Velocity> g(order+1);
    for (int& q : g[1]) {
        std::cin >> q;
        assert(std::cin && (q == 0 || q == 1));
    }
    std::vector<Equation> equations(count);
    int col = 0;
    for (int i = 0; i < count; ++i) {
        const Label& m = labels[i];
        Equation& e = equations[i];
        int k = -1;
        for (int j = 0; j < 6; ++j) {
            int axis = reverse ? 5-j : j;
            if (m[axis] >= 5) {
                k = axis;
                break;
            }
        }
        if (k < 0) {
            if (degrees[i] == 6 || degrees[i] == layer) r[i][0].at(col++) = 1;
        } else if (m[k] > 5) {
            Label low = m;
            low[k] -= 6;
            e.lower = index.at(low);
            e.multiple = m[k]-5;
            assert(e.lower < i);
        }
        for (int j = 0; j < 41; ++j) {
            if (k >= 0 && !first[j][k]) continue;
            Label next;
            for (int v = 0; v < 6; ++v) next[v] = m[v] + first[j][v] - 6*(k == v);
            e.terms.push_back({index.at(next), j, k < 0 ? 1 : first[j][k]});
        }
    }
    assert(col == width);
    // Each accumulator is bounded by (41*121+1)*131^2.
    for (int n = 0; n <= order; ++n) {
        if (n > 0) {
            int divisor = inverse(n, p);
            for (int i : box) {
                Period v{};
                for (const auto& term : equations[i].terms) {
                    for (int a = 1; a <= n; ++a) {
                        int c = a*g[a][term.source] % p;
                        if (!c) continue;
                        const auto& w = r[term.target][n-a];
                        for (int j = 0; j < width; ++j) v[j] += c*w[j];
                    }
                }
                for (int& x : v) x = (x % p)*divisor % p;
                if (i == 0) {
                    // Before setting g[n], r[n][0] omits exactly g[n] in
                    // the first layer for n >= 2. Keep the linear velocity.
                    if (n >= 2) for (int j = 0; j < 41; ++j) {
                        g[n][j] = (p-v[j]) % p;
                        v[j] = 0;
                    }
                    std::cout << n;
                    for (int x : v) std::cout << " " << x;
                    for (int x : g[n]) std::cout << " " << x;
                    std::cout << "\n";
                }
                std::copy(v.begin(), v.end(), r[i][n].begin());
            }
        }
        int divisor = inverse(6, p);
        for (int i : outside) {
            const Equation& e = equations[i];
            Period v{};
            if (e.lower >= 0) {
                const auto& w = r[e.lower][n];
                for (int j = 0; j < width; ++j) v[j] += e.multiple*w[j];
            }
            for (const auto& term : e.terms) {
                for (int a = 1; a <= n; ++a) {
                    int c = term.coefficient*g[a][term.source] % p;
                    if (!c) continue;
                    const auto& w = r[term.target][n-a];
                    for (int j = 0; j < width; ++j) v[j] += c*w[j];
                }
            }
            for (int j = 0; j < width; ++j) r[i][n][j] = (v[j] % p)*divisor % p;
        }
    }
}
