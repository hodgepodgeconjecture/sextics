// Evaluate all S^i B^j Fermat symbols through i+j=18 over a prime field.
// The Python driver supplies both polynomials and the ordered box basis.
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;

constexpr int limit = 18;
using Word = array<int,6>;
Word moves[12], power_sum{};
int coeff[12], inv[limit+1], fact[limit+1];
int rows[limit+1][limit+1][188];
int index_of[46656], factor[6*limit+1];
int prime;

int encode(const Word& a) {
    int index = 0;
    for (int i: a) index = 6*index+i%6;
    return index;
}

void enumerate(int step, int remaining, int i, int c) {
    if (step == 12) {
        int j = limit-remaining-i;
        int value = c*fact[i]%prime*fact[j]%prime;
        for (int n: power_sum) value = value*factor[n]%prime;
        if (value) {
            int col = index_of[encode(power_sum)];
            assert(col > 0);
            int& entry = rows[i][j][col-1];
            entry = (entry+value)%prime;
        }
        return;
    }
    // At multiplicity k the extra coefficient is coeff[step]^k / k!.
    enumerate(step+1, remaining, i, c);
    for (int k=1; k<=remaining; ++k) {
        for (int r=0; r<6; ++r) power_sum[r] += moves[step][r];
        c = c*coeff[step]%prime*inv[k]%prime;
        enumerate(step+1, remaining-k, i+(step<6 ? k : 0), c);
    }
    for (int r=0; r<6; ++r) power_sum[r] -= remaining*moves[step][r];
}

int main() {
    cin >> prime;
    assert(prime==101 || prime==109);
    for (int i=0; i<12; ++i) {
        cin >> coeff[i];
        assert(coeff[i]==1 || coeff[i]==-1);
        coeff[i] = (coeff[i]+prime)%prime;
        int sum = 0;
        for (int& x: moves[i]) {
            cin >> x;
            assert(x>=0);
            sum += x;
        }
        assert(sum==6);
    }
    for (int i=1; i<=188; ++i) {
        Word m;
        for (int& x: m) {
            cin >> x;
            assert(cin && x>=0 && x<=4);
        }
        assert(!index_of[encode(m)]);
        index_of[encode(m)] = i;
    }
    fact[0] = 1;
    for (int i=1; i<=limit; ++i) {
        fact[i] = fact[i-1]*i%prime;
        for (int x=1; x<prime; ++x) if (i*x%prime==1) inv[i]=x;
        assert(inv[i]);
    }
    for (int n=0; n<=6*limit; ++n) {
        if (n<6) factor[n] = (n<5);
        else factor[n] = factor[n-6]*(n-5)%prime*inv[6]%prime;
    }
    enumerate(0,limit,0,1);
    for (int k=0; k<=limit; ++k) for (int i=0; i<=k; ++i) {
        for (int v: rows[i][k-i]) cout << v << ' ';
        cout << '\n';
    }
}
