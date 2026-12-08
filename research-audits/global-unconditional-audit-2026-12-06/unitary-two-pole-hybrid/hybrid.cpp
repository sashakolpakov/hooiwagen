#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::int64_t;
using Count = std::uint64_t;
using Clock = std::chrono::steady_clock;
constexpr int degree = 64, prime = 257;
using Word = std::array<Integer, degree>;
using Syndrome = std::array<Integer, 2>;

void require(bool value, const char* message) {
    if (!value) throw std::runtime_error(message);
}
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}
Integer residue(Integer x, Integer modulus) {
    Integer result = x % modulus;
    return result < 0 ? result + modulus : result;
}
Integer product(Integer x, Integer y, Integer modulus) {
    return static_cast<Integer>((static_cast<__int128>(residue(x, modulus)) *
                                 residue(y, modulus)) % modulus);
}
Integer power(Integer x, Integer exponent, Integer modulus) {
    Integer result = 1;
    while (exponent > 0) {
        if (exponent % 2) result = product(result, x, modulus);
        x = product(x, x, modulus);
        exponent /= 2;
    }
    return result;
}
Integer inverse(Integer x, Integer modulus) {
    Integer a = residue(x, modulus), b = modulus, v = 1, w = 0;
    while (b) {
        Integer quotient = a / b;
        Integer remainder = a - quotient * b, next = v - quotient * w;
        a = b; b = remainder; v = w; w = next;
    }
    require(a == 1, "nonunit inverse");
    return residue(v, modulus);
}
Integer lift_root(Integer x, Integer modulus) {
    for (Integer precision = prime; precision < modulus; precision *= prime) {
        Integer residual = power(x, degree, precision * prime) + 1;
        require(residual % precision == 0, "bad Hensel residual");
        Integer derivative = degree * power(x, degree - 1, prime);
        x += precision * residue(-(residual / precision) * inverse(derivative, prime), prime);
    }
    require(power(x, degree, modulus) == modulus - 1, "bad Hensel root");
    return x;
}
Word powers(Integer x, Integer modulus) {
    Word result{};
    result[0] = 1;
    for (int j = 1; j < degree; ++j) result[j] = product(result[j-1], x, modulus);
    return result;
}
void add(Count& target, Count value) {
    require(target <= std::numeric_limits<Count>::max() - value, "count overflow");
    target += value;
}

struct Case {
    std::string name;
    Integer denominator;
    int cutoff;
    std::vector<int> positive_roots, negative_roots;
};
struct Work {
    Count ids_scanned=0, orbit_marks=0, representatives=0, centered_coefficients=0;
    Count initial_syndrome_coefficients=0, dp_cells_initialized=0, dp_count_cells_cleared=0;
    Count dp_cells_scanned=0, dp_active_states=0, dp_transition_attempts=0;
    Count dp_energy_rejects=0, dp_updates=0, dp_created_states=0, dp_peak_active=0;
    Count dp_witness_codes_stored=0, dp_witness_coefficients_decoded=0;
    Count fractional_nodes=0, fractional_child_attempts=0, fractional_cap_rejects=0;
    Count fractional_syndrome_updates=0, witness_coefficient_checks=0, witness_root_checks=0;
};
struct Result {
    Count cosets=0, center_pass=0;
    std::array<Count,6> count{}, integral{};
    int minimum=0;
    Word witness{};
    Work work;
    double preprocessing_seconds=0, dp_seconds=0, fractional_seconds=0, verify_seconds=0;
};
struct Task { Word center; Syndrome syndrome; Count orbit; Integer cost; };

class Hybrid {
public:
    explicit Hybrid(Case test): test_(test), q_(test.denominator), scale_(q_*q_),
                               cap_(scale_*test.cutoff) {
        auto start=Clock::now();
        require(test.cutoff <= 5, "packed witness requires cutoff at most five");
        for (int r:test.positive_roots)
            pos_.push_back(powers(lift_root(r,scale_),scale_));
        for (int r:test.negative_roots) {
            Integer root=lift_root(r,q_);
            roots_.push_back(root);
            neg_.push_back(powers(inverse(root,q_),q_));
        }
        make_plan();
        result_.preprocessing_seconds=elapsed(start);
    }
    Result run() {
        auto start=Clock::now();
        integral_dp();
        result_.dp_seconds=elapsed(start);
        start=Clock::now();
        for (const auto& task:tasks_) {
            center_=task.center; word_=center_;
            enumerate_lifts(0,task.cost,task.syndrome,task.orbit);
        }
        result_.fractional_seconds=elapsed(start);
        start=Clock::now();
        verify_witness();
        result_.verify_seconds=elapsed(start);
        return result_;
    }
private:
    Case test_;
    Integer q_,scale_,cap_;
    std::vector<Integer> roots_;
    std::vector<Word> neg_,pos_;
    std::vector<Task> tasks_;
    Word center_{},word_{};
    Result result_;

    Count mark_orbit(Syndrome start,std::vector<bool>& seen) {
        auto current=start;
        Count size=0;
        do {
            Integer id=current[0]+q_*current[1];
            require(!seen[id],"colliding orbit");
            seen[id]=true; ++size; ++result_.work.orbit_marks;
            for (unsigned i=0;i<roots_.size();++i)
                current[i]=product(current[i],roots_[i],q_);
        } while(current!=start);
        require(size==(start==Syndrome{}?1:2*degree),"unexpected orbit length");
        return size;
    }
    Integer centered_cost(Syndrome amplitudes) {
        Integer cost=0;
        for (int j=0;j<degree;++j) {
            Integer numerator=0;
            for (unsigned i=0;i<neg_.size();++i) numerator+=amplitudes[i]*neg_[i][j];
            center_[j]=residue(numerator+q_/2,q_)-q_/2;
            cost+=center_[j]*center_[j];
            ++result_.work.centered_coefficients;
        }
        return cost;
    }
    Syndrome initial_syndrome() {
        Syndrome result{};
        for (unsigned i=0;i<pos_.size();++i) {
            Integer value=0;
            for (int j=0;j<degree;++j) {
                value=residue(value+product(center_[j],pos_[i][j],scale_),scale_);
                ++result_.work.initial_syndrome_coefficients;
            }
            require(value%q_==0,"bad envelope");
            result[i]=value/q_;
        }
        return result;
    }
    void make_plan() {
        Integer states=1;
        for (unsigned i=0;i<neg_.size();++i) states*=q_;
        require(states==prime*prime,"unexpected envelope cardinality");
        std::vector<bool> seen(states,false);
        for (Integer id=0;id<states;++id) {
            ++result_.work.ids_scanned;
            if(seen[id]) continue;
            ++result_.work.representatives;
            Count orbit=mark_orbit({id%q_,id/q_},seen);
            result_.cosets+=orbit;
            Integer cost=centered_cost({id%q_,id/q_});
            if(cost>cap_) continue;
            result_.center_pass+=orbit;
            if(id!=0) tasks_.push_back({center_,initial_syndrome(),orbit,cost});
        }
        require(result_.cosets==static_cast<Count>(states),"missing cosets");
    }
    void integral_dp() {
        const Integer states=pos_.size()==1?q_:q_*q_;
        require(states==prime*prime,"unexpected syndrome cardinality");
        const Integer cells=(test_.cutoff+1)*states;
        std::vector<Count> previous(cells,0),next(cells,0),words(cells,0),next_words(cells,0);
        result_.work.dp_cells_initialized=4*cells;
        previous[0]=1;
        result_.work.dp_created_states=1;
        result_.work.dp_witness_codes_stored=1;
        result_.work.dp_peak_active=1;
        for(int j=0;j<degree;++j) {
            std::fill(next.begin(),next.end(),0);
            result_.work.dp_count_cells_cleared+=cells;
            Count new_states=0;
            const Integer w1=pos_[0][j]%q_;
            const Integer w2=pos_.size()==2?pos_[1][j]%q_:0;
            for(int e=0;e<=test_.cutoff;++e) {
                for(Integer id=0;id<states;++id) {
                    ++result_.work.dp_cells_scanned;
                    const Integer old_index=e*states+id;
                    Count ways=previous[old_index];
                    if(!ways) continue;
                    ++result_.work.dp_active_states;
                    const Integer z1=pos_.size()==1?id:id%q_;
                    const Integer z2=pos_.size()==1?0:id/q_;
                    for(int u=-2;u<=2;++u) {
                        ++result_.work.dp_transition_attempts;
                        if(e+u*u>test_.cutoff) {
                            ++result_.work.dp_energy_rejects;
                            continue;
                        }
                        Integer next_id=residue(z1+u*w1,q_);
                        if(pos_.size()==2) next_id+=q_*residue(z2+u*w2,q_);
                        const Integer index=(e+u*u)*states+next_id;
                        if(next[index]==0) {
                            Count code=words[old_index];
                            if(u!=0) {
                                unsigned digit=(j+1)*4+(u<0?u+2:u+1);
                                require(code<=(std::numeric_limits<Count>::max()>>9),"packed witness overflow");
                                code=(code<<9)|digit;
                            }
                            next_words[index]=code;
                            ++new_states;
                            ++result_.work.dp_created_states;
                            ++result_.work.dp_witness_codes_stored;
                        }
                        add(next[index],ways);
                        ++result_.work.dp_updates;
                    }
                }
            }
            result_.work.dp_peak_active=std::max(result_.work.dp_peak_active,new_states);
            previous.swap(next); words.swap(next_words);
        }
        for(int e=0;e<=test_.cutoff;++e) {
            result_.integral[e]=previous[e*states];
            result_.count[e]=previous[e*states];
            if(e>0 && previous[e*states] && result_.minimum==0) {
                result_.minimum=e;
                Count code=words[e*states];
                while(code) {
                    unsigned digit=code&511;
                    int j=static_cast<int>(digit>>2)-1;
                    const std::array<int,4> coefficient{-2,-1,1,2};
                    require(j>=0 && j<degree && result_.witness[j]==0,"bad packed coordinate");
                    result_.witness[j]=q_*coefficient[digit&3];
                    ++result_.work.dp_witness_coefficients_decoded;
                    code>>=9;
                }
            }
        }
    }
    // Copied fractional traversal: choose the next nonzero lift coordinate,
    // its sign and magnitude. Instrumentation does not alter its pruning.
    void enumerate_lifts(int start,Integer cost,Syndrome syndrome,Count orbit) {
        ++result_.work.fractional_nodes;
        if(syndrome==Syndrome{}) {
            require(cost%scale_==0,"nonintegral energy in unitary ideal");
            int grade=static_cast<int>(cost/scale_);
            add(result_.count[grade],orbit);
            if(grade>0 && (result_.minimum==0 || grade<result_.minimum)) {
                result_.minimum=grade;
                result_.witness=word_;
            }
        }
        for(int j=start;j<degree;++j) {
            for(int sign:{-1,1}) {
                for(Integer k=sign;;k+=sign) {
                    ++result_.work.fractional_child_attempts;
                    Integer next_cost=cost+scale_*k*k+2*q_*k*center_[j];
                    if(next_cost>cap_) {
                        ++result_.work.fractional_cap_rejects;
                        break;
                    }
                    Syndrome next=syndrome;
                    for(unsigned i=0;i<pos_.size();++i) {
                        next[i]=residue(syndrome[i]+k*pos_[i][j],q_);
                        ++result_.work.fractional_syndrome_updates;
                    }
                    word_[j]=center_[j]+q_*k;
                    enumerate_lifts(j+1,next_cost,next,orbit);
                    word_[j]=center_[j];
                }
            }
        }
    }
    void verify_witness() {
        require(result_.minimum>0,"no nonzero witness through cap");
        Integer energy=0;
        for(Integer coefficient:result_.witness) {
            energy+=coefficient*coefficient;
            ++result_.work.witness_coefficient_checks;
        }
        require(energy==result_.minimum*scale_,"wrong witness energy");
        for(int j=0;j<degree;++j) {
            int root=static_cast<int>(power(9,2*j+1,prime));
            if(std::find(test_.negative_roots.begin(),test_.negative_roots.end(),root)!=test_.negative_roots.end())
                continue;
            bool positive=std::find(test_.positive_roots.begin(),test_.positive_roots.end(),root)!=test_.positive_roots.end();
            Integer modulus=positive?scale_:q_;
            Word evaluations=powers(lift_root(root,modulus),modulus);
            Integer value=0;
            for(int k=0;k<degree;++k) {
                value=residue(value+product(result_.witness[k],evaluations[k],modulus),modulus);
                ++result_.work.witness_coefficient_checks;
            }
            require(value==0,"witness misses a defining ideal valuation");
            ++result_.work.witness_root_checks;
        }
        for(int e=1;e<result_.minimum;++e) require(result_.count[e]==0,"minimum disagrees with theta");
        require(result_.count[result_.minimum]>0,"empty purported minimum");
    }
};

template<class Array> void print_array(const Array& values,unsigned count) {
    std::cout<<"[";
    for(unsigned i=0;i<count;++i) { if(i) std::cout<<","; std::cout<<values[i]; }
    std::cout<<"]";
}
void print_result(const Case& test,const Result& result,double total) {
    std::cout<<"{\"name\":\""<<test.name<<"\",\"cutoff\":"<<test.cutoff
             <<",\"denominator\":"<<test.denominator<<",\"cosets\":"<<result.cosets
             <<",\"center_pass\":"<<result.center_pass<<",\"theta\":";
    print_array(result.count,test.cutoff+1);
    std::cout<<",\"integral_theta\":"; print_array(result.integral,test.cutoff+1);
    std::cout<<",\"minimum\":"<<result.minimum<<",\"signed_minimum_count\":"<<result.count[result.minimum]
             <<",\"witness_numerator\":"; print_array(result.witness,degree);
    std::cout<<",\"witness_denominator\":"<<test.denominator<<",\"witness_verified\":true"
             <<",\"preprocessing_seconds\":"<<result.preprocessing_seconds
             <<",\"dp_seconds\":"<<result.dp_seconds<<",\"fractional_seconds\":"<<result.fractional_seconds
             <<",\"verification_seconds\":"<<result.verify_seconds<<",\"total_seconds\":"<<total
             <<",\"work\":{";
    const Work& w=result.work;
#define FIELD(name) std::cout<<"\"" #name "\":"<<w.name<<",";
    FIELD(ids_scanned) FIELD(orbit_marks) FIELD(representatives) FIELD(centered_coefficients)
    FIELD(initial_syndrome_coefficients) FIELD(dp_cells_initialized) FIELD(dp_count_cells_cleared)
    FIELD(dp_cells_scanned) FIELD(dp_active_states) FIELD(dp_transition_attempts) FIELD(dp_energy_rejects)
    FIELD(dp_updates) FIELD(dp_created_states) FIELD(dp_peak_active) FIELD(dp_witness_codes_stored)
    FIELD(dp_witness_coefficients_decoded) FIELD(fractional_nodes) FIELD(fractional_child_attempts)
    FIELD(fractional_cap_rejects) FIELD(fractional_syndrome_updates) FIELD(witness_coefficient_checks)
#undef FIELD
    std::cout<<"\"witness_root_checks\":"<<w.witness_root_checks<<"}}";
}
int main() {
    const auto start=Clock::now();
    require(power(9,degree,prime)==prime-1 && inverse(9,prime)==200,"invalid public quartet");
    const std::vector<Case> tests{
        {"F",prime,4,{9,248},{200,57}},
        {"E",prime,5,{9,57},{200,248}},
        {"FE",prime*prime,4,{9},{200}}
    };
    std::cout<<"{\"status\":\"complete\",\"degree\":64,\"prime\":257,\"cases\":[";
    for(unsigned i=0;i<tests.size();++i) {
        auto case_start=Clock::now();
        Result result=Hybrid(tests[i]).run();
        double total=elapsed(case_start);
        if(i) std::cout<<",";
        print_result(tests[i],result,total);
        std::cout.flush();
    }
    std::cout<<"],\"whole_program_seconds\":"<<elapsed(start)<<"}\n";
}
