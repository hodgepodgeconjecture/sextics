// Reduce rows over F_5[lambda]. Higher lambda-degree comes first, then
// higher column index. No division by a nonconstant polynomial.
#include <algorithm>
#include <cassert>
#include <iostream>
using namespace std;

template<int n, int m, int limit> void reduce() {
    unsigned char rows[m][limit*n];
    int lead[m], slot[n], inv[5] = {0,1,3,2,4};
    cin.read(reinterpret_cast<char*>(rows), sizeof(rows));
    assert(cin);
    for (auto &row : rows) for (auto x : row) assert(x < 5);
    fill(slot, slot+n, -1);
    for (int t = 0; t < m; t++) {
        lead[t] = limit*n-1;
        int i = t;
        while (true) {
            int &v = lead[i];
            while (v >= 0 && !rows[i][v]) v--;
            if (v < 0) break;
            int c = v%n;
            int j = slot[c];
            if (j < 0) {
                slot[c] = i;
                break;
            }
            if (v < lead[j]) {
                slot[c] = i;
                i = j;
                continue;
            }
            int d = v-lead[j];
            assert(d%n == 0);
            int u = 5-rows[i][v]*inv[rows[j][lead[j]]]%5;
            for (int l = 0; l <= lead[j]; l++)
                rows[i][l+d] = (rows[i][l+d]+u*rows[j][l])%5;
            assert(!rows[i][v]);
        }
    }
    for (int i = 0; i < n; i++) {
        assert(slot[i] >= 0);
        auto &row = rows[slot[i]];
        assert(row[i] && all_of(row+i+1, row+limit*n, [](int x){return !x;}));
    }
    cout << n << " constant triangular pivots over F_5[lambda]." << endl;
}

int main() {
    reduce<280,420,24>();
    reduce<70,84,33>();
    assert(cin.peek() == EOF);
}
