// Produce the constant 1 by polynomial operations in F_5.
// Only success is meaningful. Pair selection need not prove completeness.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;

using Key = uint64_t;
using Row = vector<pair<Key, int>>;
using Task = tuple<Key, int, int>;
vector<Row> rows;
vector<Key> leads;
set<Task> pending;
int nvars;

// Graded reverse lex. All exponents and total degrees stay below 100.
// key = 2^56 deg - sum_i exponent_i 2^(8i). Products add keys.
int degree(Key x) { return int((x + (Key(1) << 55)) >> 56); }
int power(Key x, int i) { return int(((-x) >> (8*i)) & 255); }
Key term(int i, int n) {
    assert(0 <= n && n < 100);
    return (Key(n) << 56) - (Key(n) << (8*i));
}
bool dividesMonomial(Key x, Key y) {
    // The first negative exponent difference sets a high bit.
    return ((x-y) & 0x80808080808080ULL) == 0;
}
Key quotient(Key x, Key y) {
    for (int i=0; i<nvars; i++) assert(power(x,i) >= power(y,i));
    return x-y;
}
Key common(Key x, Key y) {
    Key z = 0;
    for (int i=0; i<nvars; i++) z += term(i, max(power(x,i),power(y,i)));
    assert(degree(z) < 100);
    return z;
}

// Return a + c * t * b. Both input rows are in decreasing order.
Row combine(const Row& a, const Row& b, Key t, int c) {
    assert(!b.empty() && degree(b.front().first)+degree(t) < 100);
    Row out;
    out.reserve(a.size()+b.size());
    size_t i=0, j=0;
    while (i<a.size() || j<b.size()) {
        if (j==b.size() || (i<a.size() && a[i].first>b[j].first+t)) {
            out.push_back(a[i++]);
        } else {
            int v = b[j].second*c;
            if (i<a.size() && a[i].first==b[j].first+t) v += a[i++].second;
            if (v%5) out.emplace_back(b[j].first+t, v%5);
            ++j;
        }
    }
    return out;
}

void submit(Row q) {
    int n = int(rows.size());
    for (size_t z=0; z<q.size();) {
        Key a = q[z].first;
        int i = n-1;
        while (i>=0 && !dividesMonomial(leads[i],a)) --i;
        if (i<0) ++z;
        else q = combine(q,rows[i],quotient(a,leads[i]),5-q[z].second);
    }
    if (q.empty()) return;
    const int inv[] = {0,1,3,2,4};
    int c = inv[q[0].second];
    for (auto& u:q) u.second = u.second*c%5;
    Key a = q[0].first;
    for (int i=0; i<n; ++i) {
        Key m = common(a,leads[i]);
        if (m != a+leads[i]) pending.emplace(m,i,n);
    }
    rows.push_back(move(q));
    leads.push_back(a);
}

bool active(int i, int j) {
    return pending.count({common(leads[i],leads[j]),min(i,j),max(i,j)});
}
int main() {
    int count;
    cin >> nvars >> count;
    assert(cin && nvars>=1 && nvars<=7 && count>0);
    for (int i=0; i<count; i++) {
        Row q;
        int size;
        cin >> size;
        assert(cin && size>0);
        for (int j=0; j<size; j++) {
            int c, total=0;
            cin >> c;
            assert(cin && c>0 && c<5);
            Key a=0;
            for (int k=0; k<nvars; k++) {
                int v;
                cin >> v;
                assert(cin && v>=0 && v<100);
                total += v;
                a += term(k,v);
            }
            assert(total<100 && degree(a)==total);
            q.emplace_back(a,c);
        }
        sort(q.rbegin(),q.rend());
        for (size_t j=1; j<q.size(); j++) assert(q[j-1].first > q[j].first);
        submit(move(q));
    }
    while (!pending.empty() && leads.back()!=0) {
        auto [m,i,j] = *pending.begin();
        pending.erase(pending.begin());
        bool skip = false;
        for (int k=0; k<int(rows.size()); k++) {
            if (k!=i && k!=j && dividesMonomial(leads[k],m) && !active(i,k) && !active(j,k)) {
                skip = true;
                break;
            }
        }
        if (skip) continue;
        auto a = combine({},rows[i],quotient(m,leads[i]),1);
        submit(combine(a,rows[j],quotient(m,leads[j]),4));
    }
    if (rows.empty() || rows.back()!=Row{{0,1}}) return 1;
    cout << "1\n";
}
