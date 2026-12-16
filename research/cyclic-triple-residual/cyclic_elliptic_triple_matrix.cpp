// Determinants for one sheet of cyclic-elliptic-triple-projection.md.
// Build with DIM=4 for the support and fixed-V tests, DIM=5 for fixed lambda.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using namespace std;
using F = int;
static_assert(DIM == 4 || DIM == 5);
constexpr int n = DIM == 4 ? 625 : 3125;
short addition[n][n], multiplication[n][n];
F negative[n], reciprocal[n];
F add(F a, F b) { return addition[a][b]; }
F mul(F a, F b) { return multiplication[a][b]; }
F sub(F a, F b) { return add(a, negative[b]); }
F power(F a, int k) {
    int r = 1;
    for (; k; k /= 2, a = mul(a,a)) if (k % 2) r = mul(a,r);
    return r;
}

void init() {
    // Codes use base-five digits, in the power basis in increasing order.
    // t^4 = 2 or t^5 = t - 1.
    int p[5] = {1,5,25,125,625};
    for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
        int h[9] = {}, sum = 0, m = 0;
        for (int k = 0; k < DIM; k++) {
            int c = i/p[k] % 5;
            sum += p[k]*((c+j/p[k]) % 5);
            for (int r = 0; r < DIM; r++) h[k+r] += c*(j/p[r] % 5);
        }
        for (int k = 2*DIM-2; k >= DIM; k--) {
            if (DIM == 4) h[k-DIM] += 2*h[k];
            else {
                h[k-DIM] -= h[k];
                h[k-DIM+1] += h[k];
            }
        }
        for (int k = 0; k < DIM; k++) m += p[k]*((h[k] % 5+5) % 5);
        addition[i][j] = addition[j][i] = sum;
        multiplication[i][j] = multiplication[j][i] = m;
        if (m == 1) reciprocal[i] = j, reciprocal[j] = i;
        if (!sum) negative[i] = j, negative[j] = i;
    }
    for (int i = 1; i < n; i++) assert(reciprocal[i]);
}

struct Term { int c,v,l,a,f,d,b; };
vector<Term> input[6];
constexpr int sizeM = 204;
struct Mono {
    int f,d,b;
    int weight() const { return f+2*d+3*b; }
};
vector<Mono> basis;
int num[22][22][22], shift[sizeM][sizeM], lo[18];
struct Row { int p,t; };
vector<Row> rows;
using Poly = array<F,sizeM>;
using Out = array<F,4>;

void inputs() {
    for (int i = 0; i < 6; i++) {
        int m;
        cin >> m;
        assert(cin && m > 0);
        for (int j = 0; j < m; j++) {
            Term x;
            cin >> x.c >> x.v >> x.l >> x.a >> x.f >> x.d >> x.b;
            assert(cin && x.c > 0 && x.c < 5);
            assert(min({x.v,x.l,x.a,x.f,x.d,x.b}) >= 0);
            assert(x.l+2*x.a+x.f+2*x.d+3*x.b <= 4+i);
            input[i].push_back(x);
        }
    }
    for (int w = 0; w <= 16; w++) {
        lo[w] = basis.size();
        for (int d = 0; 2*d <= w; d++) for (int b = 0; 3*b+2*d <= w; b++) {
            int f = w-2*d-3*b;
            num[f][d][b] = basis.size();
            basis.push_back({f,d,b});
        }
    }
    assert(basis.size() == sizeM && lo[10] == 53);
    lo[17] = sizeM;
    for (int i = 0; i < sizeM; i++) for (int j = 0; j < sizeM; j++) {
        auto x = basis[i], y = basis[j];
        shift[i][j] = x.weight()+y.weight() > 16 ? -1 : num[x.f+y.f][x.d+y.d][x.b+y.b];
    }
}

struct Equations {
    F tab[6][5][53] = {};
    Equations(int v, int l) {
        for (int i = 0; i < 6; i++) for (auto t : input[i]) {
            int id = num[t.f][t.d][t.b];
            assert(id < lo[5+i]);
            int val = mul(t.c, mul(power(v,t.v),power(l,t.l)));
            tab[i][t.a][id] = add(tab[i][t.a][id],val);
        }
    }
    void at(int a, F E[][53]) const {
        for (int j = 0; j < 6; j++) for (int i = 0; i < lo[5+j]; i++) {
            F c = 0;
            for (int k = (4+j-basis[i].weight())/2; k >= 0; k--) c = add(mul(c,a),tab[j][k][i]);
            E[j][i] = c;
        }
    }
};

// Choose the rows once. At all later evaluations, including specializations
// where any selected minor drops rank, use these same rows.
void choose(int v) {
    int h[6][53] = {};
    Equations(v,1).at(0,h);
    vector<int> free_mon;
    for (int w = 0; w <= 16; w++) {
        Poly T[50] = {};
        for (int j = 0; j < 3; j++) if (w >= 4+j) {
            for (int t = lo[w-4-j]; t < lo[w-3-j]; t++) {
                Poly p = {};
                for (int k = lo[4+j]; k < lo[5+j]; k++) p[shift[t][k]] = h[j][k];
                for (int k = lo[w]; k < lo[w+1]; k++) if (p[k]) {
                    auto &u = T[k-lo[w]];
                    if (!u[k]) {
                        int a = reciprocal[p[k]];
                        for (int l = k; l < lo[w+1]; l++) u[l] = mul(a,p[l]);
                        rows.push_back({j,t});
                        break;
                    }
                    int c = p[k];
                    for (int l = k; l < lo[w+1]; l++) p[l] = sub(p[l],mul(c,u[l]));
                }
            }
        }
        for (int k = lo[w]; k < lo[w+1]; k++) if (!T[k-lo[w]][k]) free_mon.push_back(k);
    }
    assert(free_mon.size() == 20 && free_mon[0] == 0);
    for (int k : free_mon) {
        assert(basis[k].weight() <= 9);
        rows.push_back({3,k});
    }
    assert(rows.size() == sizeM);
    int wt = 0;
    vector<int> counts(4);
    for (auto r : rows) {
        counts[r.p]++;
        wt += r.p+4+basis[r.t].weight();
    }
    for (auto t : basis) wt -= t.weight();
    assert(wt == 140 && counts == vector<int>({102,52,30,20}));
    if (v == 5) {
        assert(free_mon == vector<int>({0,1,2,3,4,5,6,7,9,10,13,14,15,19,21,22,29,30,40,52}));
    }
}

// Use the last-row cofactor functional to get four determinants at once.
// Common first 203 rows, with the unshifted P_4 row moved to the end.
Out calculate(const Equations &q, int a) {
    int E[6][53];
    q.at(a,E);
    F T[sizeM][sizeM] = {};
    F det = 1;
    int perm[sizeM], rank = 0;
    for (auto [j,t] : rows) {
        if (j == 3 && !t) continue;
        F p[sizeM] = {};
        for (int k = 0; k < lo[5+j]; k++) p[shift[t][k]] = E[j][k];
        int w = basis[t].weight()+4+j;
        int i = lo[w+1]-1;
        for (; i >= 0; i--) if (p[i]) {
            F c = p[i];
            if (!T[i][i]) {
                det = mul(det,c);
                perm[rank++] = i;
                for (int k = 0; k <= i; k++) T[i][k] = mul(p[k],reciprocal[c]);
                break;
            }
            for (int k = 0; k <= i; k++) p[k] = sub(p[k],mul(c,T[i][k]));
        }
        if (i < 0) return {};
    }
    assert(rank == sizeM-1);
    int pos = 0;
    while (T[pos][pos]) pos++;
    perm[rank] = pos;
    for (int j = 0; j < sizeM; j++) while (perm[j] != j) {
        int k = perm[j];
        perm[j] = perm[k];
        perm[k] = k;
        det = negative[det];
    }
    F test[sizeM] = {};
    test[pos] = det;
    for (int i = pos+1; i < lo[10]; i++) {
        int c = 0;
        for (int j = pos; j < i; j++) c = add(c,mul(T[i][j],test[j]));
        test[i] = negative[c];
    }
    Out y = {0,test[0],0,0};
    for (int j : {3,4,5}) {
        int v = 0;
        for (int k = 0; k < lo[5+j]; k++) v = add(v,mul(E[j][k],test[k]));
        y[j == 3 ? 0 : j-2] = v;
    }
    return y;
}

template<class V> void interpolate(const vector<int> &z, vector<V> &u) {
    int k = z.size();
    assert(int(u.size()) == k);
    for (int i = 1; i < k; i++) for (int j = k-1; j >= i; j--) {
        int inv = reciprocal[sub(z[j],z[j-i])];
        assert(inv);
        for (int t = 0; t < int(u[j].size()); t++) u[j][t] = mul(sub(u[j][t],u[j-1][t]),inv);
    }
    for (int i = k-2; i >= 0; i--) for (int j = i; j+1 < k; j++) {
        for (int t = 0; t < int(u[j].size()); t++) u[j][t] = sub(u[j][t],mul(z[i],u[j+1][t]));
    }
}

vector<int> representatives(int bound) {
    vector<int> reps, done(n);
    for (int i = 0; i < bound; i++) if (!done[i]) {
        reps.push_back(i);
        int j = i;
        do {
            done[j] = 1;
            j = power(j,5);
        } while (j != i);
    }
    return reps;
}

// For each V reconstruct H(lambda,a) on the full triangle j+2i<=140.
// At step x the a-coefficients above floor((140-x)/2) have already
// been determined as polynomials in lambda. Subtract them first.
void support() {
    assert(DIM == 4);
    vector<int> reps = representatives(n);
    assert(reps.size() == 165);
    #pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < int(reps.size()); k++) {
        int v = reps[k];
        array<array<int,71>,141> T = {};
        for (int x = 0; x <= 140; x++) {
            Equations q(v,x);
            int t = (140-x)/2;
            vector<array<int,1>> val(t+1);
            vector<int> grid(t+1);
            iota(grid.begin(),grid.end(),0);
            for (int a : grid) {
                int d = calculate(q,a)[0];
                int y = 0;
                for (int i = 70; i > t; i--) {
                    int c = 0;
                    for (int j = 140-2*i; j >= 0; j--) c = add(mul(c,x),T[j][i]);
                    y = add(mul(y,a),c);
                }
                val[a][0] = sub(d,mul(y,power(a,t+1)));
            }
            interpolate(grid,val);
            for (int i = 0; i <= t; i++) T[x][i] = val[i][0];
            if (x % 2 == 0) {
                vector<array<int,1>> col(x+1);
                vector<int> nodes(x+1);
                iota(nodes.begin(),nodes.end(),0);
                for (int j = 0; j <= x; j++) col[j][0] = T[j][t];
                interpolate(nodes,col);
                for (int j = 0; j <= x; j++) T[j][t] = col[j][0];
            }
        }
        for (int j = 0; j <= 140; j++) for (int i = 0; i <= (140-j)/2; i++)
            if (T[j][i]) assert(j+i <= 113 && 2*j+i <= 214);
        for (int x : {142,208,400}) {
            int y = 0, a = x+5;
            for (int j = 140; j >= 0; j--) {
                int c = 0;
                for (int i = (140-j)/2; i >= 0; i--) c = add(mul(c,a),T[j][i]);
                y = add(mul(y,x),c);
            }
            assert(y == calculate(Equations(v,x),a)[0]);
        }
    }
    cout << "Verified the support at all 625 values of V." << endl;
}

void slice(int spec) {
    // DIM=5 holds lambda fixed and evaluates V=3+x. DIM=4 holds V
    // fixed and evaluates lambda=x. In both cases interpolate in a.
    constexpr bool fixed_lambda = DIM == 5;
    int count = fixed_lambda ? 846 : 146;
    vector<int> grid(74), nodes(count);
    iota(nodes.begin(),nodes.end(),0);
    iota(grid.begin(),grid.end(),0);
    vector<vector<int>> table(n,vector<int>(4*grid.size()));
    vector<int> reps = fixed_lambda ? representatives(count) : nodes;
    if (fixed_lambda) assert(spec == 1 || spec == 2);
    #pragma omp parallel for schedule(dynamic)
    for (int r = 0; r < int(reps.size()); r++) {
        int x = reps[r];
        Equations q(fixed_lambda ? add(x,3) : spec, fixed_lambda ? spec : x);
        vector<Out> data(grid.size());
        for (int a : grid) data[a] = calculate(q,a);
        interpolate(grid,data);
        for (int a : grid) for (int j = 0; j < 4; j++) table[x][4*a+j] = data[a][j];
        if (fixed_lambda) {
            for (int y = x;;) {
                int z = power(y,5);
                if (z == x) break;
                for (int a : grid) for (int j = 0; j < 4; j++)
                    table[z][4*a+j] = power(table[y][4*a+j],5);
                y = z;
            }
        }
    }
    table.resize(count);
    interpolate(nodes,table);
    int weight[4] = {140,133,141,142};
    for (int x = 0; x < count; x++) for (int a : grid)
        for (int j = 0; j < (fixed_lambda ? 1 : 4); j++) {
            int c = table[x][4*a+j];
            if (!c) continue;
            if (fixed_lambda) assert(c < 5 && x+4*a <= 840);
            else assert(2*a+x <= weight[j]);
            cout << j << " " << x << " " << a << " " << c << "\n";
        }
}

int main(int argc, char **argv) {
    assert(argc == 3);
    init();
    inputs();
    int spec = stoi(argv[2]);
    assert(spec >= 0 && spec < n);
    string mode = argv[1];
    choose(mode == "adapt" ? spec : 5);
    if (mode == "support") support();
    else {
        assert(mode == "adapt" || mode == "slice");
        slice(spec);
    }
}
