// Local length bound for the diagonal split, see cyclic-axis-splits.md.
// C++17. The first four exponents track u,T,x,w (3 bits each), the
// remaining five track a,b,c,d,e (4 bits each), to parameter order 11.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using Word = std::uint32_t;
constexpr int prime = 1009, limit = 11;
constexpr Word spatial = 4095;
constexpr Word u = 1, T = 8, x = 64, w = 512;
constexpr Word a = 1u << 12, b = 1u << 16, c = 1u << 20;
constexpr Word d = 1u << 24, e = 1u << 28;
constexpr std::array<Word, 4> variables = {u, T, x, w};
constexpr std::array<Word, 5> parameters = {a, b, c, d, e};

int mod(std::int64_t z) {
    int r = z % prime;
    return r < 0 ? r + prime : r;
}

int inv(int z) {
    for (int j = 1; j < prime; ++j) if (mod(z*j) == 1) return j;
    assert(false);
    return 0;
}

using Poly = std::unordered_map<Word, int>;
using Equations = std::map<Word, Poly>;

void add(Poly& dest, const Poly& f, int coefficient = 1, Word shift = 0) {
    for (auto [m, v] : f) {
        auto& z = dest[m+shift];
        z = mod(z + coefficient*v);
    }
}

void product(Poly& dest, const Poly& f, const Poly& g, int coefficient = 1) {
    for (auto [m, v] : f) {
        int cv = mod(coefficient*v);
        if (cv) for (auto [n, y] : g) if (y) {
            auto& z = dest[m+n];
            z = mod(z + cv*y);
        }
    }
}

using Series = std::array<Poly, limit+1>;

Equations jets() {
    const int k = mod(5*inv(7)), half = inv(2), kh = mod(k*half);
    const int iD = inv(mod(2-kh*kh));  // p=1
    const Poly A{{a+u, 1}, {b+w, 1}, {c+x, 1}};
    const Poly Fy{{3*u+T+x, k}, {4*T+x, k}, {2*u+x+2*w, k}, {u+3*T+w, k}};
    std::array<Series, 7> Y;  // Y[h][j] is order j of y^h
    Y[1][1] = {{d+u, 1}, {e+w, 1}};
    std::array<Series, 4> B;
    Equations equations;
    Poly vpower{{0, 1}};
    const int binomial[] = {1, 6, 15, 20, 15, 6, 1};
    for (int j = 1; j <= limit; ++j) {
        for (int h = 2; h <= 6; ++h)
            for (int i = 1; i <= j-h+1; ++i)
                product(Y[h][j], Y[1][i], Y[h-1][j-i]);
        Poly f;
        if (j <= 6) {
            Poly next;
            product(next, vpower, A);
            vpower.swap(next);
            add(f, vpower, binomial[j], (6-j)*T);
        }
        add(f, Y[6][j]);
        product(f, Fy, Y[1][j]);
        Poly tmp, cube;
        product(tmp, A, Y[1][j-1]);
        add(f, tmp, k, 3*u+x);
        add(f, tmp, k, 3*T+x);
        add(f, Y[3][j], k, u+w+T);
        product(cube, A, Y[3][j-1]);
        add(f, cube, k, u+w);
        // B[1] stores B_T - k B_u/2 to diagonalize the inverse Gram block.
        for (int i = 1; i <= j/2; ++i) {
            int factor = (i*2 == j ? -1 : -2);
            for (int r = 0; r < 4; ++r)
                product(f, B[r][i], B[r][j-i], factor*(r == 1 ? iD : 1));
        }
        Poly dy;
        for (auto [m, z] : f) if (z) {
            Word s = m & spatial;
            if (s == 2*u+T+x+2*w || s == 2*u+2*x+2*w) {
                Word t = s - (2*u+x+2*w);
                dy[(m & ~spatial)+t] = mod(-z*inv(k));
            }
        }
        add(Y[1][j], dy);
        product(f, Fy, dy);
        for (auto [m, z] : f) if (z) {
            int r = 0;
            while (r < 4 && (m/variables[r])%8 < 3) ++r;
            if (r == 4) {
                Word s = m & spatial;
                assert(s != 2*u+T+x+2*w && s != 2*u+2*x+2*w);
                equations[s][m & ~spatial] = z;
            } else {
                B[r][j][m - 3*variables[r]] = mod(half*z);
            }
        }
        add(B[1][j], B[0][j], -kh);
    }
    return equations;
}

int degree(Word m) {
    int n = 0;
    for (Word v : parameters) n += (m/v)%16;
    return n;
}

int grade(Word m) {
    int h = 0;
    constexpr int weights[] = {2, 1, 3, 5, 4};
    for (int i = 0; i < 5; ++i) h += weights[i]*((m/parameters[i])%16);
    return h%6;
}

void enumerate(std::vector<Word>& words, int low = 0, Word m = 0) {
    words.push_back(m);
    if (degree(m) < limit) for (int i = low; i < 5; ++i)
        enumerate(words, i, m+parameters[i]);
}

void reduce(const Equations& eq) {
    std::vector<Word> words;
    enumerate(words);
    assert(words.size() == 4368);
    // Earlier degree first, then higher a,b,c,d,e exponents first.
    std::sort(words.begin(), words.end(), [](Word s, Word t) {
        if (degree(s) != degree(t)) return degree(s) < degree(t);
        for (Word v : parameters) if ((s/v)%16 != (t/v)%16)
            return (s/v)%16 > (t/v)%16;
        return false;
    });
    std::array<std::vector<Word>, 6> blocks;
    std::unordered_map<Word, int> idx;
    for (Word m : words) {
        auto& block = blocks[grade(m)];
        idx[m] = block.size();
        block.push_back(m);
    }
    int hilbert[limit+1] = {};
    std::set<Word> top;
    for (int h = 0; h < 6; ++h) {
        const auto& block = blocks[h];
        int n = block.size();
        std::vector<std::vector<int>> pivots(n);
        for (auto& [s, f] : eq) {
            assert(!f.empty());
            int g = grade(f.begin()->first);
            for (auto [m, z] : f) assert(grade(m) == g);
            for (Word t : blocks[(h+6-g)%6]) {
                int maxdeg = limit-degree(t);
                if (maxdeg < 2) continue;
                std::vector<int> row(n);
                for (auto [m, z] : f) if (degree(m) <= maxdeg)
                    row[idx.at(m+t)] = z;
                for (int j = 0; j < n; ++j) {
                    int z = row[j]%prime;
                    if (!z) continue;
                    if (pivots[j].empty()) {
                        int scale = inv(z);
                        for (int l = j; l < n; ++l)
                            row[l] = mod((row[l]%prime)*scale);
                        row.swap(pivots[j]);
                        break;
                    }
                    for (int l = j+1; l < n; ++l)
                        row[l] += (prime-z)*pivots[j][l];
                }
            }
        }
        // At most n <= 800 additions below 1009^2 per entry of a row.
        assert(n <= 800);
        for (int j = 0; j < n; ++j) if (pivots[j].empty()) {
            ++hilbert[degree(block[j])];
            if (degree(block[j]) == limit) top.insert(block[j]);
        }
    }
    const std::set<Word> expected{
        11*a, 10*a+b, 10*a+c, 9*a+2*b,
        11*b, 10*b+a, 10*b+c, 9*b+2*a,
        11*c, 10*c+a, 10*c+b
    };
    assert(top == expected);
    std::cout << "Transverse Hilbert function through degree 11";
    for (int t : hilbert) std::cout << ' ' << t;
    std::cout << "\n";
}
}

int main() {
    auto equations = jets();
    assert(equations.size() == 8);
    reduce(equations);
}
