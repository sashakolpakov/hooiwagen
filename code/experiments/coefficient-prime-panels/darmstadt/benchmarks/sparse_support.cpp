// Read word-601161490.json and word-655135883.json produced by public_words.py.
// Certify lower bounds for every integer representation using few rotated columns.
//
// For a support S of exactly s columns V_i, write m for the least eigenvalue of its
// Gram matrix and choose a corresponding nonzero eigenvector z. Take T to consist of
// its r largest entries in absolute value, with signs e_i. For any nonnegative weights
// w_i of positive total W set v=sum_T w_i e_i V_i and d_i=e_i<V_i,v>. Let H be the
// sum of the s-r largest |<V_j,v>| outside T. The weighted eigen-equations give
//   sum_T (d_i-m w_i)|z_i| = -sum_{S minus T} <V_j,v> z_j.
// If every d_i >= t w_i/s and sum_T d_i-H >= t W/s, then m>=t/s: assuming
// m<t/s, the least top magnitude times H would strictly bound the left side below
// while bounding the right side above. A shorter eigenvector uses the row bound.
// Any integer vector supported on S has squared coefficient norm >=s, hence its
// actual image has squared Euclidean norm >=t. This includes coefficients beyond +/-1.
// Common rotation and a global sign fix one anchor at x_0 or y_0 with positive sign.
// Further anchors may come from either orbit and carry either sign.
#include <algorithm>
#include <cstdlib>
#include <functional>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::int64_t;
constexpr int max_columns = 512, max_support = 15, max_anchors = 5;
using Column = std::array<Integer, max_columns>;

struct Certificate {
    int n, first_cut, packing_cut;
    Integer first_grade, packing_floor;
    std::array<Column, max_columns> gram{};
    std::array<int, max_anchors> anchor{}, sign{};
    std::array<unsigned long long, max_anchors + 1> visited{}, expanded{};

    Certificate(const std::vector<int>& x, const std::vector<int>& y, int first,
                int packing, Integer first_target, Integer packing_target)
        : n(static_cast<int>(x.size())), first_cut(first), packing_cut(packing),
          first_grade(first_target), packing_floor(packing_target) {
        if (y.size()!=x.size() || n<3 || 2*n>max_columns || first<3 ||
            packing<first || packing>max_support || packing>2*n)
            throw std::invalid_argument("invalid dimensions");
        std::vector<std::vector<Integer>> rows(2*n, std::vector<Integer>(n));
        for (int base : {0,n}) {
            const auto& word = base == 0 ? x : y;
            for (int j=0; j<n; ++j) {
                if (word[j] < -100000 || word[j] > 100000)
                    throw std::invalid_argument("coordinate outside exact int64 range");
                rows[base][j]=word[j];
            }
            for (int i=base+1; i<base+n; ++i)
                for (int j=0; j<n; ++j)
                    rows[i][j]=j ? rows[i-1][j-1] : -rows[i-1].back();
        }
        for (int i=0; i<2*n; ++i)
            for (int j=0; j<=i; ++j)
                gram[i][j]=gram[j][i]=std::inner_product(
                    rows[i].begin(), rows[i].end(), rows[j].begin(), Integer(0));
    }

    Integer target(int support) const {
        return support<=first_cut ? first_grade : packing_floor;
    }

    // Test the still-active support sizes with one choice of nonnegative weights.
    // corr[j]=<V_j,v>, v=sum w_i sign_i V_i; all menus have positive total weight.
    unsigned unresolved(int r, unsigned active, const Column& corr,
                        int base_weight, int altered, int delta) const {
        std::array<Integer, max_anchors> diagonal{};
        Integer sum=0;
        for (int i=0; i<r; ++i) {
            diagonal[i]=sign[i]*corr[anchor[i]];
            sum+=diagonal[i];
        }
        Column tail;
        for (int j=0; j<2*n; ++j) tail[j]=std::abs(corr[j]);
        for (int i=0; i<r; ++i) tail[anchor[i]]=0;
        const int needed=packing_cut-r;
        std::partial_sort(tail.begin(),tail.begin()+needed,tail.begin()+2*n,
                          std::greater<Integer>());
        Integer budget=0;
        for (int s=r; s<=packing_cut; ++s) {
            if (s>r) budget+=tail[s-r-1];
            if (!(active & (1U<<s))) continue;
            const Integer t=target(s);
            if (s*(sum-budget) < t*(r*base_weight+delta)) continue;
            bool pass=true;
            for (int i=0; i<r; ++i)
                if (s*diagonal[i] < t*(base_weight+(i==altered ? delta : 0))) pass=false;
            if (pass) active &= ~(1U<<s);
        }
        return active;
    }

    bool visit(int r, unsigned active, const Column& corr) {
        ++visited[r];
        active=unresolved(r,active,corr,1,-1,0);
        for (int base : {1,2}) for (int delta : {1,-1}) for (int i=0; i<r && active; ++i) {
            Column adjusted;
            for (int j=0; j<2*n; ++j)
                adjusted[j]=base*corr[j]+delta*sign[i]*gram[anchor[i]][j];
            active=unresolved(r,active,adjusted,base,i,delta);
        }
        if (!active) return true;
        ++expanded[r];
        if (r==max_anchors || (active & (1U<<r))) return false;
        for (int j=0; j<2*n; ++j) {
            if (std::find(anchor.begin(),anchor.begin()+r,j)!=anchor.begin()+r) continue;
            anchor[r]=j;
            for (int direction : {1,-1}) {
                sign[r]=direction;
                Column next;
                for (int k=0; k<2*n; ++k) next[k]=corr[k]+direction*gram[j][k];
                if (!visit(r+1,active,next)) return false;
            }
        }
        return true;
    }

    bool run() {
        Integer diagonal=std::numeric_limits<Integer>::max(), off=0;
        for (int i=0; i<2*n; ++i) {
            diagonal=std::min(diagonal,gram[i][i]);
            for (int j=0; j<i; ++j) off=std::max(off,std::abs(gram[i][j]));
        }
        // With fewer than r nonzero eigenvector entries use their own principal submatrix.
        // The first two support sizes use the same direct row bound.
        unsigned active=0;
        for (int s=1; s<=packing_cut; ++s) {
            if (s*(diagonal-(s-1)*off)>=target(s)) continue;
            if (s<3) return false;
            const int fewer=std::min(s,max_anchors-1);
            if (s*(diagonal-(fewer-1)*off)<target(s)) return false;
            active|=1U<<s;
        }
        for (int first : {0,n}) for (int j=first+1; j<2*n; ++j)
            for (int k=j+1; k<2*n; ++k) for (int a : {1,-1}) for (int b : {1,-1}) {
                anchor[0]=first; anchor[1]=j; anchor[2]=k;
                sign[0]=1; sign[1]=a; sign[2]=b;
                Column corr;
                for (int i=0; i<2*n; ++i) corr[i]=gram[first][i]+a*gram[j][i]+b*gram[k][i];
                if (!visit(3,active,corr)) return false;
            }
        return true;
    }
};

std::vector<int> read_word(const std::string& path) {
    std::ifstream input(path);
    std::vector<int> result(256);
    char separator;
    if (!(input>>separator) || separator!='[') throw std::runtime_error("expected JSON array");
    for (int i=0; i<256; ++i) {
        if (!(input>>result[i]>>separator) || separator!=(i==255 ? ']' : ','))
            throw std::runtime_error("expected 256 JSON integers");
    }
    if (input>>separator) throw std::runtime_error("unexpected trailing input");
    return result;
}

int main(int argc,char** argv) {
    try {
        if (argc!=2 && argc!=4)
            throw std::invalid_argument("usage: sparse_support authenticated-word-directory [improvement-cut packing-cut]");
        const std::string dir=argv[1];
        auto x=read_word(dir+"/word-601161490.json"), y=read_word(dir+"/word-655135883.json");
        // Word authentication, exact congruences, and the coprime indices are checked by public_words.py.
        int first=argc==4 ? std::stoi(argv[2]) : 11, packing=argc==4 ? std::stoi(argv[3]) : 12;
        const auto start=std::chrono::steady_clock::now();
        Certificate run(x,y,first,packing,601161490,31360004);
        if (run.gram[0][0]!=601161490 || run.gram[256][256]!=655135883)
            throw std::invalid_argument("unexpected generator grade");
        bool complete=run.run();
        double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<"{\"certified\":"<<(complete?"true":"false")<<",\"improvement_support\":"<<first
                 <<",\"packing_support\":"<<packing<<",\"visited_then_expanded\":[";
        for (int r=3; r<=max_anchors; ++r) {
            if (r>3) std::cout<<',';
            std::cout<<'['<<run.visited[r]<<','<<run.expanded[r]<<']';
        }
        std::cout<<"],\"wall_seconds\":"<<seconds<<"}\n";
        return complete ? 0 : 1;
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 2; }
}
