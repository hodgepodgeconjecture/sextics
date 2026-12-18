// Taylor ranks for cyclic-prym-transverse.md. Prepared with OpenAI Codex assistance.
// C++17. Use the same six-dimensional residue orbit in both reduction orders.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>

namespace {
using Four = std::array<int, 4>;
using Five = std::array<int, 5>;
using Six = std::array<int, 6>;
using Key = long long;
using Vector = std::array<int, 208>;
constexpr int bound = 62;
constexpr Four alpha{1, 3, 1, 1};
int p, k, i6;
bool backwards;
std::unordered_map<Key, Six> cache;

int inv(int a) {
    a = (a % p + p) % p;
    for (int b = 1; b < p; ++b)
        if (a*b % p == 1) return b;
    assert(false);
    return 0;
}

Key key(Four m) {
    Key b = 0;
    for (int i : m) {
        assert(i >= 0 && i < 512);
        b = b*512+i;
    }
    return b;
}

struct Step {
    Key word;
    Six lower;
    int d;
};

// Entry i belongs to the box residue of m+i*alpha modulo six.
Six add(Six b, int d, Six v) {
    for (int i = 0; i < 6; ++i)
        b[(i+1)%6] = (b[(i+1)%6]+d*v[i]) % p;
    return b;
}

Six reduce(Four m) {
    std::vector<Step> path;
    Six end{};
    while (true) {
        Key u = key(m);
        auto found = cache.find(u);
        if (found != cache.end()) {
            end = found->second;
            break;
        }
        int slot = 0;
        while (slot < 4 && m[backwards ? 3-slot : slot] < 5) ++slot;
        if (slot == 4) {
            end[0] = 1;
            break;
        }
        if (backwards) slot = 3-slot;
        int h = int(path.size())-1;
        while (h >= 0 && path[h].word != u) --h;
        if (h >= 0) {
            // A cycle shifts by a multiple of six. Solve for the starting vector.
            int c = 1;
            assert((path.size()-h) % 6 == 0);
            for (int i = int(path.size())-1; i >= h; --i) {
                end = add(path[i].lower, path[i].d, end);
                c = c*path[i].d % p;
            }
            int v = inv(1-c);
            for (int& x : end) x = x*v % p;
            break;
        }
        int b = (m[slot]-5)*i6 % p;
        int d = (p-k*alpha[slot]*i6 % p) % p;
        m[slot] -= 6;
        Six lower{};
        if (b) {
            lower = reduce(m);
            for (int& x : lower) x = x*b % p;
        }
        path.push_back({u, lower, d});
        for (int j = 0; j < 4; ++j) m[j] += alpha[j];
    }
    while (!path.empty()) {
        Step a = path.back();
        path.pop_back();
        end = add(a.lower, a.d, end);
        cache.emplace(a.word, end);
    }
    return end;
}

int rank(std::vector<Vector> a, int order) {
    a.resize(4*(order+1));
    int r = 0;
    for (int j = 0; j < 208 && r < int(a.size()); ++j) {
        int i = r;
        while (i < int(a.size()) && !a[i][j]) ++i;
        if (i == int(a.size())) continue;
        std::swap(a[r], a[i]);
        int d = inv(a[r][j]);
        for (int& x : a[r]) x = x*d % p;
        for (int l = r+1; l < int(a.size()); ++l) {
            int v = p-a[l][j];
            if (v != p)
                for (int u = j; u < 208; ++u)
                    a[l][u] = (a[l][u]+v*a[r][u]) % p;
        }
        ++r;
    }
    return r;
}

std::vector<Vector> taylor() {
    std::map<Five, int> cols;
    for (int v = 0; v <= 4; ++v)
    for (int T : {0, 3})
    for (int x = 0; x <= 4; ++x)
    for (int y = 0; y <= 4; ++y)
    for (int w = 0; w <= 4; ++w) {
        if ((v+T+x+y+w) % 6 == 1)
            cols.emplace(Five{v, T, x, y, w}, int(cols.size()));
    }
    assert(cols.size() == 208);
    std::vector<int> mix(bound+1, 1), last(bound+1, 1), wr(2*bound+2, 1);
    for (int i = 1; i <= bound; ++i) {
        last[i] = last[i-1]*(p-inv(i)) % p;
        mix[i] = mix[i-1]*(p-k)*inv(i) % p;
    }
    wr[5] = 0;
    for (int i = 6; i < int(wr.size()); ++i)
        wr[i] = wr[i-6]*(i-5)*i6 % p;

    std::vector<Vector> rows(4*(bound+1));
    // n omits the last (diagonal) count, reinserted by the f loop.
    for (int n = 0; n <= bound; ++n)
    for (int a = 0; a <= n; ++a)
    for (int b = 0; a+b <= n; ++b)
    for (int c = 0; a+b+2*c <= n; ++c) {
        if ((n-a-b-2*c) % 3) continue;
        int m = (n-a-b-2*c)/3;
        for (int d = 0; d <= m; ++d) {
            int e = m-d;
            int coeff = mix[a]*mix[b] % p*mix[c] % p*mix[d] % p*mix[e] % p;
            Four num{b+e, 3*(a+d), c+e, a+3*b+c+e};
            for (int h : {0, 2, 3, 4}) {
                int row = h == 0 ? 0 : h-1;
                int z = 2*n-3*m+(h == 4);
                if (z % 6 == 5) continue;
                Four exponent = num;
                if (h < 4) ++exponent[h];
                Six red = reduce(exponent);
                for (int i = 0; i < 6; ++i) {
                    if (!red[i]) continue;
                    Five box{0, 0, 0, 0, z%6};
                    for (int j = 0; j < 4; ++j)
                        box[j] = (exponent[j]+i*alpha[j]) % 6;
                    int id = cols.at(box);
                    for (int f = 0; n+6*f <= bound; ++f) {
                        int& v = rows[4*(n+6*f)+row][id];
                        v = (v+coeff*red[i] % p*last[f] % p*wr[z+6*f]) % p;
                    }
                }
            }
        }
    }
    return rows;
}
}  // namespace

int main() {
    for (int prime : {1009, 1013}) {
        p = prime;
        k = 5*inv(7) % p;
        i6 = inv(6);
        backwards = false;
        cache.clear();
        auto rows = taylor();
        std::cout << p << " ranks";
        for (int n : {0, 30, 60, 61, 62}) std::cout << ' ' << rank(rows, n);
        std::cout << std::endl;
        assert(rank(rows, 62) == 208);
        if (prime == 1009) {
            backwards = true;
            cache.clear();
            auto check = taylor();
            assert(check == rows);
            std::cout << "All entries agree in reverse order" << std::endl;
        }
    }
}
