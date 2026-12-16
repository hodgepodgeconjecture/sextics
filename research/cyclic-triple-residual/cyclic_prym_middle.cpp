// Exact divided-power coefficients for the middle Frobenius test.
// Uses the multinomial grouping of cyclic_prym_frobenius.cpp.
// Prepared with OpenAI Codex assistance.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Index = std::array<int, 6>;
using std::vector;

vector<Index> indices(int sector, int degree, int weight, int parity) {
    vector<Index> labels;
    for (int u=1; u<=degree; ++u)
    for (int v=1; v<=degree; ++v)
    for (int t=1; t<=degree; ++t)
    for (int x=1; x<=degree; ++x)
    for (int y=1; y<=degree; ++y) {
        int w = degree-u-v-t-x-y;
        if (w<=0 || (u+2*w)%3!=weight || (x+y+w-3)%2!=parity || (t-1)%3!=sector) continue;
        labels.push_back({u,v,t,x,y,w});
    }
    return labels;
}

int main(int argc, char** argv) {
    assert(argc==3 || argc==5 || argc==6);
    const int p=std::stoi(argv[1]), sector=std::stoi(argv[2]);
    const int weight=argc>=5 ? std::stoi(argv[3]) : 0;
    const int parity=argc>=5 ? std::stoi(argv[4]) : 1;
    const bool first_only=argc==6;
    assert(!first_only || std::string(argv[5])=="first");
    assert(p==37 && sector>=0 && sector<3 && weight>=0 && weight<3);
    assert(parity==0 || parity==1);
    const int mod=p*p*p, total=3*p-3, dim=13*p/3+1;
    const auto mul = [=](int a, int b){ return int((std::int64_t(a)*b)%mod); };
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
    auto outputs=indices(sector,18,weight,parity);
    for (int degree: {6,12,18}) {
        if (first_only && degree!=12) continue;
        auto inputs=indices(sector,degree,weight,parity);
        int n=degree/6*p-3;
        for (const auto& in:inputs) {
            for (const auto& out:outputs) {
                Index target;
                for (int i=0; i<6; ++i) target[i] = p*in[i]-out[i];
                const auto [u,v,t,x,y,w] = target;
                int result = 0;
                for (int b=0; b<=v && 3*b<=y && b<=u && b<=w; ++b)
                for (int a=rem(x-v+b); a<=x && 2*a+b<=w
                                    && a+3*b<=y && 2*a+b<=u; a+=6)
                for (int h=rem(y-x-3*b); 2*a+b+h<=w && a+3*b+h<=y
                                    && 2*a+b+h<=u && 3*h<=t; h+=6) {
                    if ((w-2*a-b-h)%6 || (u-2*a-b-h)%3 || t%3) continue;
                    int i=(u-2*a-b-h)/3, j=t/3-h;
                    assert(i<dim && j<dim);
                    for (int s=rem(v-b); s<=n && b+s<=v && a+s<=x
                                        && a+3*b+h+s<=y; s+=6) {
                        if ((i+j+s)%2 || i+j+s>2*n) continue;
                        int val=K[position(i,j,s)];
                        if (!val) continue;
                        int pv=(v-b-s)/6, px=(x-a-s)/6;
                        int py=(y-a-3*b-h-s)/6, pw=(w-2*a-b-h)/6;
                        int pure=pv+px+py+pw;
                        assert(a+b+h+pure+(i+j+s)/2==n);
                        int term=mul(mul(val,five[a+b+h]),seven[pure]);
                        int left=n;
                        for (int multiplicity: {a,b,h,pv,px,py,pw}) {
                            assert(multiplicity>=0 && multiplicity<=left);
                            term=mul(term,choose[left][multiplicity]);
                            left-=multiplicity;
                        }
                        result=(result+term)%mod;
                    }
                }
                std::cout << result << ' ';
            }
            std::cout << '\n';
        }
    }
}
