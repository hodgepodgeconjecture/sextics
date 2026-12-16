// Second enumeration of (10) in cyclic-surface-inertia.md.
// Scan every integer u instead of using the piecewise formula's breakpoint.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>

using Int = std::int64_t;

bool check(Int n, Int a, Int b, Int v, Int w, Int expected250) {
    Int best = std::numeric_limits<Int>::max();
    Int evaluated = 0;
    for (Int y = 0; 6*y <= 5*v; ++y) {
        for (Int c = 0; c+y <= 2160; ++c) {
            const Int x10 = std::max(60*n-2*w, 50*n+10*c-6*w);
            if (10*(c+y)*(c+y) < x10*std::max(c, b)) continue;
            for (Int u = 0; u <= y; ++u) {
                // As a function of t the margin decreases up to min(a,c)
                // and is concave on [a,c] if a <= c.
                for (Int t : {c, std::min(c, a)}) {
                    const Int z75 = 75*std::max(t, a)
                        + std::max(18*y+42*u-15*v, 120*u-50*v);
                    best = std::min(best, x10*z75-750*(t+u)*(t+u));
                    ++evaluated;
                }
            }
        }
    }
    std::cout << evaluated << " endpoint evaluations, minimum times 750 = "
              << best << '\n';
    return best == 3*expected250 && best > 0;
}

int main() {
    return check(129, 24, 24, 216, 432, 887400)
        && check(201, 48, 48, 432, 432, 1036224)
        && check(129, 48, 144, 432, 216, 344808) ? 0 : 1;
}
