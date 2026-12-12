// Exact cap-12 and cap-24 checks for the preselected degree-32, modulus-6 graph.
// c++ -O3 -std=c++20 experiments/fresh_odd_graph_parity.cpp -o /tmp/fresh_odd_graph_parity
// /tmp/fresh_odd_graph_parity
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Mask = std::uint32_t;
using Block = std::array<int, 32>;
using Matrix = std::array<Block, 32>;
using Augmented = std::array<std::array<int, 64>, 32>;

void require(bool value, const char* message) {
    if (!value) throw std::runtime_error(message);
}
int residue(int x, int p) { return (x % p + p) % p; }
int energy(const Block& a) {
    int e = 0;
    for (int v : a) e += v * v;
    return e;
}
Block multiply(const Block& a, const Block& b) {
    Block out{};
    for (int i = 0; i < 32; ++i)
        for (int j = 0; j < 32; ++j)
            out[(i+j)%32] += (i+j < 32 ? 1 : -1) * a[i] * b[j];
    return out;
}
Block mod_product(const Block& a,const Block& b) {
    Block v=multiply(a,b);
    for(int& c:v) c=residue(c,3);
    return v;
}
Block conjugate(const Block& a) {
    Block v{};v[0]=a[0];
    for(int j=1;j<32;++j) v[32-j]=-a[j];
    return v;
}
Block denominator() {
    Block g{};                        // 1 + X^-1 + X^-3 in X^32 = -1.
    g[0] = 1; g[31] = g[29] = -1;
    return g;
}
Block numerator() {
    Block b{};                        // X^5 (1+X^16) (1+X+X^3).
    for (int j : {5, 6, 8, 21, 22, 24}) b[j] = 1;
    return b;
}
Block binary_slope() {
    Block a{};
    for (int j : {0, 1, 2, 3, 4, 6, 9}) a[2*j] = 1;
    return a;
}
Block equation(const Block& x, const Block& y) {
    static const Block g = denominator(), b = numerator();
    Block result = multiply(g, y), rhs = multiply(b, x);
    for (int i = 0; i < 32; ++i) result[i] = residue(result[i]-rhs[i],3);
    return result;
}
Matrix transfer() {
    // Solve all 32 column problems at once: the even-block matrix times T
    // equals minus the odd-block matrix, in the full odd graph equation.
    Augmented system{};
    for (int lane = 0; lane < 2; ++lane) {
        for (int pos = 0; pos < 16; ++pos) {
            for (int parity = 0; parity < 2; ++parity) {
                Block x{}, y{};
                (lane ? y : x)[2*pos+parity] = 1;
                Block column = equation(x,y);
                for (int i = 0; i < 32; ++i)
                    system[i][32*parity+16*lane+pos] = residue((parity ? -1 : 1)*column[i],3);
            }
        }
    }
    const auto original = system;
    for (int j = 0; j < 32; ++j) {
        int k = j;
        while (k < 32 && system[k][j] == 0) ++k;
        require(k < 32,"singular even-block system");
        std::swap(system[j],system[k]);
        int inverse = system[j][j];
        for (int& v : system[j]) v = residue(inverse*v,3);
        for (int i = 0; i < 32; ++i) {
            if (i == j || !system[i][j]) continue;
            int mult = system[i][j];
            for (int t = 0; t < 64; ++t)
                system[i][t] = residue(system[i][t]-mult*system[j][t],3);
        }
    }
    Matrix T{};
    for (int i = 0; i < 32; ++i)
        for (int j = 0; j < 32; ++j) T[i][j]=system[i][j+32];
    for (int i = 0; i < 32; ++i)
        for (int j = 0; j < 32; ++j) {
            int a=0;
            for (int k=0;k<32;++k) a+=original[i][k]*T[k][j];
            require(residue(a,3)==original[i][32+j],"transfer verification");
        }
    return T;
}

// Disjoint bit masks encode residues 1 and -1 on the 32 output positions.
struct Ternary {
    Mask plus{}, minus{};
    Ternary neg() const { return {minus,plus}; }
};
Ternary operator+(Ternary a,Ternary b) {
    const Mask az=~(a.plus|a.minus), bz=~(b.plus|b.minus);
    return {(az&b.plus)|(a.plus&bz)|(a.minus&b.minus),
            (az&b.minus)|(a.minus&bz)|(a.plus&b.plus)};
}
Mask shift_pair(Mask a) {
    const auto lo = std::rotl(static_cast<std::uint16_t>(a),1);
    const auto hi = std::rotl(static_cast<std::uint16_t>(a>>16),1);
    return static_cast<Mask>(lo) | (static_cast<Mask>(hi)<<16);
}
bool canonical_support(Mask c) {
    Mask s = c;
    for (int j=1;j<16;++j) { s=shift_pair(s); if(s<c) return false; }
    return true;
}
std::vector<Mask> binary_code() {
    std::array<Mask,16> rows{};
    for(int j=0;j<16;++j) {
        rows[j]=Mask{1}<<j;
        for(int a:{0,1,2,3,4,6,9}) rows[j]|=Mask{1}<<(16+(j+a)%16);
    }
    std::vector<Mask> code(65536);
    int d=32;
    for (Mask x=1;x<65536;++x) {
        code[x]=code[x&(x-1)]^rows[std::countr_zero(x)];
        int w=std::popcount(code[x]);
        require(w%4==0,"binary graph not doubly even");
        d=std::min(d,w);
    }
    require(d==8,"binary graph distance");
    return code;
}
void check_physical(const Block& odd,const Block& even,int expected) {
    Block x{},y{};
    for(int i=0;i<16;++i) {
        x[2*i]=even[i]; x[2*i+1]=odd[i];
        y[2*i]=even[16+i]; y[2*i+1]=odd[16+i];
    }
    Block by=multiply(binary_slope(),x);
    for(int i=0;i<32;++i) require(residue(y[i]-by[i],2)==0,"binary witness");
    require(equation(x,y)==Block{} && energy(x)+energy(y)==expected,"physical witness");
    std::cout<<" witness numerator_energy="<<expected<<" x=";
    for(int i=0;i<32;++i) if(x[i]) std::cout<<" "<<i<<":"<<x[i];
    std::cout<<" y=";
    for(int i=0;i<32;++i) if(y[i]) std::cout<<" "<<i<<":"<<y[i];
    std::cout<<"\n";
}

void verify_graph_and_upper_bounds() {
    Block D=denominator(),N=numerator(),one{},inv{},base=D;one[0]=inv[0]=1;
    // Both factors over F_3 have degree 16; verify the proposed inverse directly.
    for(unsigned e=43046719;e;e>>=1) {
        if(e&1) inv=mod_product(inv,base);
        base=mod_product(base,base);
    }
    require(mod_product(D,inv)==one,"denominator unit");
    Block dd=mod_product(D,conjugate(D)),nn=mod_product(N,conjugate(N));
    for(int j=0;j<32;++j) require(residue(dd[j]+nn[j],3)==0,"odd graph self-duality");
    // The numerator norm is 0 mod 3 by the graph identity, and 0 mod 4
    // by the doubly even binary code. Thus the physical metric has even grades.
    Block odd{},even{};even[0]=6;
    check_physical(odd,even,36);
    for(int i=0;i<16;++i) {
        even[i]=2*D[2*i];odd[i]=2*D[2*i+1];
        even[16+i]=2*N[2*i];odd[16+i]=2*N[2*i+1];
    }
    check_physical(odd,even,36);
    require(energy(D)==3 && energy(N)==6 && residue(2*D[0],3)!=0,"non-axis witness outside 3A");
}

struct Search {
    int cap;
    const std::vector<Mask>& code;
    std::array<Ternary,32> cols{};
    Block u{};
    std::array<std::uint64_t,3> counts{}; // all-even, signed binary weight 8, weight 12
    std::uint64_t light=0;
    int best=0;

    bool test(Ternary v,int cost,int group) {
        ++counts[group];
        Mask support=v.plus|v.minus;
        int wt=std::popcount(support), room=cap-cost;
        if(wt>room) return false;
        ++light;
        for(Mask c:code) {
            int other=wt+3*std::popcount(support&~c)+9*std::popcount(c&~support);
            if(other>room) continue;
            Block even{};
            for(int j=0;j<32;++j) {
                Mask bit=Mask{1}<<j;
                int a=(v.plus&bit)?1:(v.minus&bit)?-1:0;
                even[j]=c&bit ? (a?a:3) : -2*a;
            }
            require(energy(u)==cost && energy(even)==other,"lift costs");
            best=cost+other;
            check_physical(u,even,best);
            return true;
        }
        return false;
    }

    bool even_words(int start,int used,Ternary v) {
        if(used && test(v,4*used,0)) return true;
        if(4*(used+1)>cap/2) return false;
        for(int j=start;j<32;++j)
            for(int sign:{1,-1}) {
                // A nonzero all-even block may be negated globally.
                if(!used && sign<0) continue;
                u[j]=2*sign;
                if(even_words(j+1,used+1,v+(sign>0?cols[j].neg():cols[j]))) return true;
                u[j]=0;
            }
        return false;
    }

    bool signed_words(Mask support) {
        int w=std::popcount(support),group=w==8?1:2;
        std::vector<int> sites;
        Ternary v{};
        for(int j=0;j<32;++j) if(support&(Mask{1}<<j)) {
            sites.push_back(j);u[j]=1;v=v+cols[j];
        }
        // The first nonzero odd entry may be made positive by global negation.
        for(unsigned i=0;i<(1U<<(w-1));++i) {
            if(i) {
                int j=sites[1+std::countr_zero(i)];
                v=v+(u[j]>0?cols[j]:cols[j].neg()); // -2 = 1 mod 3.
                u[j]=-u[j];
            }
            if(test(v,w,group)) return true;
            if(w+4>cap/2) continue;
            for(int j=0;j<32;++j) if(!(support&(Mask{1}<<j))) {
                for(int sign:{1,-1}) {
                    u[j]=2*sign;
                    if(test(v+(sign>0?cols[j].neg():cols[j]),w+4,group)) return true;
                }
                u[j]=0;
            }
        }
        for(int j:sites) u[j]=0;
        return false;
    }

    bool run() {
        // If u=0 then the other block is 0 mod 3. A nonzero binary residue
        // costs at least 8*9; the zero binary residue costs at least 6^2.
        require(cap<36 && cap/2<=12,"small-block classification range");
        if(even_words(0,0,{})) return true;
        for(Mask c:code) {
            int w=std::popcount(c);
            if(w && w<=cap/2 && canonical_support(c) && signed_words(c)) return true;
        }
        return false;
    }
};

int main() {
    auto T=transfer();auto code=binary_code();
    verify_graph_and_upper_bounds();
    std::array<Ternary,32> cols{};
    for(int j=0;j<32;++j) for(int i=0;i<32;++i) {
        if(T[i][j]==1) cols[j].plus|=Mask{1}<<i;
        if(T[i][j]==2) cols[j].minus|=Mask{1}<<i;
    }
    std::cout<<"fixed n=32 p=3 binary_distance=8 single_odd_transfer_weights="
             <<std::popcount(cols[0].plus|cols[0].minus)<<","
             <<std::popcount(cols[16].plus|cols[16].minus)<<"\n";
    int minimum=6;
    for(int cap:{12,24}) {
        Search s{cap,code,cols};
        bool hit=s.run();
        std::cout<<"cap="<<cap<<" found="<<hit<<" all_even="<<s.counts[0]
                 <<" weight8="<<s.counts[1]<<" weight12="<<s.counts[2]
                 <<" transfer_support_pass="<<s.light<<"\n";
        if(hit){minimum=s.best/6;break;}
    }
    // A native single numerator coordinate 6 gives energy 36 and lies in L.
    std::cout<<"certified_minimum="<<minimum<<"\n";
}
