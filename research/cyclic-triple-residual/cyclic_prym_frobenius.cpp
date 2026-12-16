// Divided coefficients for the fixed cyclic sextic, computed modulo p^2.
// The driver restricts this rectangular array to the gradient annihilator.
// Prepared with OpenAI Codex assistance.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>

using Index = std::array<int, 6>;
using std::vector;

// Strictly positive exponents, shifted from degree six by (1,...,1).
vector<Index> indices(int sector) {
    vector<Index> labels;
    for (int u=1; u<=7; ++u)
    for (int v=1; v<=7; ++v)
    for (int t=1; t<=7; ++t)
    for (int x=1; x<=7; ++x)
    for (int y=1; y<=7; ++y) {
        int w = 12-u-v-t-x-y;
        if (w<=0 || (u+2*w)%3 || (x+y+w)%2 || (t-1)%3!=sector) continue;
        labels.push_back({u,v,t,x,y,w});
    }
    assert(labels.size()==(sector ? 28 : 45));
    return labels;
}

void write_labels(const vector<Index>& labels) {
    for (const auto& b: labels) {
        for (int u: b) std::cout << u << ' ';
        std::cout << '\n';
    }
}

// Independent mod-p enumeration. Normalize every pure coefficient to 1.
namespace direct {
constexpr int mixed[6][6] = {
    {3,1,0,1,1,0}, {3,0,3,0,0,0}, {2,0,0,1,1,2},
    {1,1,0,0,3,1}, {1,0,3,0,1,1}, {0,1,3,1,1,0}
};
int prime, pure_weight[68], mixed_weight[68], target[46656];
int sums[45];

template<int j> void visit(const Index& remaining, int value) {
    if constexpr (j==6) {
        int key=0;
        for (int i: remaining) key=6*key+(i-1)%6;
        int col=target[key];
        if (col<0) return;
        // For fixed mixed counts these residues determine the output label.
        // All seven factors are < 67, so the product fits in a 64-bit integer.
        std::int64_t term=value;
        for (int i: remaining) term*=pure_weight[(i-1)/6];
        sums[col]=(sums[col]+term)%prime;
    } else {
        int bound=prime-1;
        for (int i=0; i<6; ++i)
            if (mixed[j][i]) bound=std::min(bound,(remaining[i]-1)/mixed[j][i]);
        for (int h=0; h<=bound; ++h) {
            Index next=remaining;
            for (int i=0; i<6; ++i) next[i]-=h*mixed[j][i];
            visit<j+1>(next,value*mixed_weight[h]%prime);
        }
    }
}

void run(int p, const vector<Index>& inputs, const vector<Index>& outputs) {
    prime=p;
    int k=1;
    while (7*k%p!=5) ++k;
    pure_weight[0]=mixed_weight[0]=1;
    for (int j=1; j<p; ++j) {
        int inv=1;
        while (inv*j%p!=1) ++inv;
        pure_weight[j]=pure_weight[j-1]*inv%p;
        mixed_weight[j]=mixed_weight[j-1]*k*inv%p;
    }
    std::fill_n(target,46656,-1);
    int ord=0;
    for (auto b: outputs) {
        int key=0;
        for (int i: b) {
            assert(1<=i && i<=6);
            key=6*key+i-1;
        }
        target[key]=ord++;
    }
    for (auto b: inputs) {
        for (int& i: b) {
            assert(1<=i && i<=6);
            i*=p;
        }
        std::fill_n(sums,45,0);
        visit<0>(b,1);
        for (int j=0; j<ord; ++j) std::cout << sums[j] << ' ';
        std::cout << '\n';
    }
}
}  // namespace direct

int main(int argc, char** argv) {
    assert(argc==3 || (argc==4 && std::string(argv[3])=="direct"));
    const int p = std::stoi(argv[1]), sector = std::stoi(argv[2]);
    assert((p==11 || p==37 || p==67) && (sector==0 || sector==1));
    // All residue products use two factors less than p^2, hence fit in int.
    const int mod = p*p, total = 2*p-2, dim = 2*p+1;
    auto inputs = indices(sector), outputs = indices((sector+1)*p%3-1);
    write_labels(inputs);
    write_labels(outputs);
    if (argc==4) {
        direct::run(p,inputs,outputs);
        return 0;
    }
    vector<vector<int>> choose(total+1, vector<int>(total+1));
    vector<int> five(total+1), seven(total+1);
    five[0] = seven[0] = choose[0][0] = 1;
    for (int i=1; i<=total; ++i) {
        choose[i][0] = 1;
        five[i] = 5*five[i-1]%mod;
        seven[i] = 7*seven[i-1]%mod;
        for (int j=1; j<=i; ++j)
            choose[i][j] = (choose[i-1][j-1]+choose[i-1][j])%mod;
    }

    // G=7(U^2+T^2)+5(UT+UV+TV) for U=u^3, T=original T^3, V=vxy.
    // K(i,j,s)=[U^i T^j V^s] G^((i+j+s)/2).
    vector<int> K(dim*dim*dim);
    auto position = [=](int i,int j,int s) { return (i*dim+j)*dim+s; };
    auto coeff = [&](int i,int j,int s) {
        return (i<0 || j<0 || s<0) ? 0 : K[position(i,j,s)];
    };
    K[0] = 1;
    for (int i=0; i<dim; ++i)
    for (int j=0; j<dim; ++j)
    for (int s=0; s<dim; ++s) {
        if (i+j+s==0 || (i+j+s)%2 || i+j+s>2*total) continue;
        int val = 7*(coeff(i-2,j,s)+coeff(i,j-2,s))
                + 5*(coeff(i-1,j-1,s)+coeff(i-1,j,s-1)+coeff(i,j-1,s-1));
        K[position(i,j,s)] = val%mod;
    }

    auto rem = [](int n) { return (n%6+6)%6; };
    for (const auto& in: inputs) {
        for (const auto& out: outputs) {
            Index target;
            for (int i=0; i<6; ++i) target[i] = p*in[i]-out[i];
            const auto [u,v,t,x,y,w] = target;
            int result = 0;
            // Counts a,b,h of u^2xyw^2, uvy^3w, uT^3yw respectively.
            // Each is < p since a p-fold exponent would have to equal in-1.
            for (int b=0; b<p && b<=v && 3*b<=y && b<=u && b<=w; ++b)
            for (int a=rem(x-v+b); a<p && a<=x && 2*a+b<=w
                                   && a+3*b<=y && 2*a+b<=u; a+=6)
            for (int h=rem(y-x-3*b); h<p && 2*a+b+h<=w && a+3*b+h<=y
                                      && 2*a+b+h<=u && 3*h<=t; h+=6) {
                if ((w-2*a-b-h)%6 || (u-2*a-b-h)%3 || t%3) continue;
                int i=(u-2*a-b-h)/3, j=t/3-h;
                assert(i<dim && j<dim);
                for (int s=rem(v-b); s<=total && b+s<=v && a+s<=x
                                      && a+3*b+h+s<=y; s+=6) {
                    if ((i+j+s)%2 || i+j+s>2*total) continue;
                    int val=K[position(i,j,s)];
                    if (!val) continue;
                    int pv=(v-b-s)/6, px=(x-a-s)/6;
                    int py=(y-a-3*b-h-s)/6, pw=(w-2*a-b-h)/6;
                    int pure=pv+px+py+pw;
                    assert(a+b+h+pure+(i+j+s)/2==total);
                    int term=val*five[a+b+h]%mod;
                    term=term*seven[pure]%mod;
                    int left=total;
                    for (int multiplicity: {a,b,h,pv,px,py,pw}) {
                        assert(multiplicity>=0 && multiplicity<=left);
                        term=term*choose[left][multiplicity]%mod;
                        left-=multiplicity;
                    }
                    result=(result+term)%mod;
                }
            }
            assert(result%p==0);
            std::cout << (p-result/p)%p << ' ';
        }
        std::cout << '\n';
    }
}
