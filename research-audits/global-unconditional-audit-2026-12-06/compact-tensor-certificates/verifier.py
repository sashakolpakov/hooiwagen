"""Exact compact fixed-tensor-Gram certificate verifier; no acquisition claim."""
from collections import Counter
from fractions import Fraction as F
from math import factorial,lcm,prod
from time import perf_counter
import sys
from flint import fmpq_mat

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)

class ResourceStop(Exception):
    pass

class Work:
    def __init__(self,limit=2000000,bit_limit=200000):
        self.counts=Counter();self.limit=limit;self.bit_limit=bit_limit;self.used=0
    def charge(self,name,amount=1):
        self.counts[name]+=amount;self.used+=amount
        if self.used>self.limit:raise ResourceStop('instrumented arithmetic-work limit')
    def note(self,*values):
        for value in values:
            if isinstance(value,F):self.note(value.numerator,value.denominator)
            else:
                bits=abs(int(value)).bit_length()
                self.counts['maximum_stored_integer_bits']=max(self.counts['maximum_stored_integer_bits'],bits)
                if bits>self.bit_limit:raise ResourceStop('stored-integer bit limit')
    def power(self,value,exponent):
        value=F(value)
        estimate=max(1 if abs(v)<=1 else v.bit_length()*exponent
                     for v in (abs(value.numerator),value.denominator))
        if estimate>self.bit_limit:raise ResourceStop('power output bit preflight')
        self.charge('exact_power_calls');self.counts['power_exponent_bits']+=exponent.bit_length()
        answer=value**exponent;self.note(answer);return answer

def psd(matrix,work,strict=False):
    a=[[F(x) for x in row] for row in matrix];n=len(a)
    if any(len(row)!=n for row in a) or any(a[i][j]!=a[j][i] for i in range(n) for j in range(n)):
        raise ValueError('Require a symmetric square matrix')
    rank=0;zeros=0
    for i in range(n):
        work.charge('psd_pivots');pivot=a[i][i];work.note(pivot)
        if pivot<0:return {'psd':False,'reason':'negative Schur pivot','index':i,'pivot':str(pivot)}
        if pivot==0:
            zeros+=1
            for j in range(i+1,n):
                work.charge('psd_offdiagonal_tests')
                if a[i][j]:return {'psd':False,'reason':'zero pivot with nonzero Schur row','index':i}
            if strict:return {'psd':False,'reason':'singular Gram','index':i}
            continue
        rank+=1
        for j in range(i+1,n):
            work.charge('psd_offdiagonal_tests')
            if not a[j][i]:continue
            for k in range(j,n):
                work.charge('psd_schur_updates')
                term=a[j][i]*a[i][k]/pivot
                a[j][k]-=term;a[k][j]=a[j][k]
                work.note(term,a[j][k])
    return {'psd':True,'rank':rank,'zero_pivots':zeros}

def normalize_product(product,dimension):
    merged=Counter()
    for factor in product:
        form=tuple(factor['form']);multiplicity=factor['multiplicity']
        if len(form)!=dimension or any(type(x) is not int for x in form):
            raise ValueError('Covectors must be integral and have the Gram dimension')
        if type(multiplicity) is not int or multiplicity<=0:
            raise ValueError('Factor multiplicities must be positive integers')
        merged[form]+=multiplicity
    answer=tuple(sorted(merged.items()))
    if not answer:raise ValueError('Degree must be positive')
    return answer

class Kernel:
    def __init__(self,gram,work=None):
        started=perf_counter();self.work=Work() if work is None else work
        self.gram=tuple(tuple(row) for row in gram);self.dimension=len(gram)
        if not self.dimension or any(len(row)!=self.dimension for row in gram):
            raise ValueError('Nonempty square Gram required')
        if any(type(x) is not int for row in gram for x in row):raise ValueError('Integral Gram required')
        for row in gram:self.work.note(*row)
        if not psd(gram,self.work,strict=True)['psd']:raise ValueError('Positive definite Gram required')
        self.work.charge('native_exact_matrix_inverse_calls')
        inverse=fmpq_mat(gram).inv()
        self.work.charge('native_exact_inverse_checks')
        identity=fmpq_mat([[int(i==j) for j in range(self.dimension)] for i in range(self.dimension)])
        assert inverse*fmpq_mat(gram)==identity
        self.inverse=tuple(tuple(F(str(x)) for x in row) for row in inverse.tolist())
        for row in self.inverse:self.work.note(*row)
        self.base_cache={};self.kernel_cache={};self.logs=[]
        self.setup_seconds=perf_counter()-started

    def pairing(self,left,right):
        self.work.charge('base_pair_requests');key=tuple(sorted((left,right)))
        if key in self.base_cache:
            self.work.charge('base_pair_cache_hits');return self.base_cache[key]
        self.work.charge('base_pair_computations');answer=F(0)
        for i,x in enumerate(left):
            for j,y in enumerate(right):
                self.work.charge('bilinear_entries_examined')
                if x and y and self.inverse[i][j]:
                    term=x*y*self.inverse[i][j];answer+=term;self.work.note(term,answer)
        self.base_cache[key]=answer;return answer

    def kernel(self,left,right):
        self.work.charge('kernel_requests');key=tuple(sorted((left,right)))
        if key in self.kernel_cache:
            self.work.charge('kernel_cache_hits');return self.kernel_cache[key]
        degree=sum(m for _,m in left)
        if degree!=sum(m for _,m in right):raise ValueError('Products must have common degree')
        # Symmetry permits either coefficient orientation; select the smaller box.
        left_bound=prod(m+1 for _,m in left);right_bound=prod(m+1 for _,m in right)
        if left_bound<right_bound:left,right=right,left
        targets=tuple(m for _,m in right);bound=prod(m+1 for m in targets)
        log={'degree':degree,'source_types':len(left),'target_types':len(right),
             'coefficient_box_bound':bound,'target_multiplicities':list(targets)}
        self.logs.append(log)
        if len(right)==1:
            self.work.charge('pure_power_target_shortcuts');answer=F(1)
            for form,m in left:
                value=self.pairing(form,right[0][0])
                if not value:answer=F(0);break
                answer*=self.work.power(value,m);self.work.note(answer)
            log['method']='pure-power target';self.kernel_cache[key]=answer;return answer
        pairings=[[self.pairing(a,b) for b,_ in right] for a,_ in left]
        denominator=lcm(*(x.denominator for row in pairings for x in row))
        integer=[[int(x*denominator) for x in row] for row in pairings]
        for row in integer:self.work.note(*row)
        self.work.note(denominator)
        zero=(0,)*len(right);states={zero:1};layers=0;peak=1
        before=self.work.counts['coefficient_transition_attempts']
        for factor,(_,multiplicity) in zip(integer,left):
            for _ in range(multiplicity):
                self.work.charge('coefficient_layers');layers+=1;new={}
                for state,coefficient in states.items():
                    self.work.charge('coefficient_states_scanned')
                    for j,value in enumerate(factor):
                        self.work.charge('coefficient_transition_attempts')
                        if state[j]==targets[j]:
                            self.work.charge('coefficient_capacity_rejects');continue
                        if value==0:
                            self.work.charge('coefficient_zero_factor_rejects');continue
                        target=state[:j]+(state[j]+1,)+state[j+1:]
                        term=coefficient*value;updated=new.get(target,0)+term
                        self.work.note(term,updated);self.work.charge('coefficient_updates')
                        if updated:new[target]=updated
                        elif target in new:
                            del new[target];self.work.charge('coefficient_zero_cancellations')
                states=new;peak=max(peak,len(states))
                if not states:break
            if not states:break
        coefficient=states.get(targets,0)
        log.update(method='truncated coefficient DP',layers=layers,peak_states=peak,
                   attempted_transitions=self.work.counts['coefficient_transition_attempts']-before)
        self.work.counts['peak_coefficient_states']=max(self.work.counts['peak_coefficient_states'],peak)
        if not coefficient:answer=F(0)
        else:
            if degree*degree.bit_length()+1>self.work.bit_limit:
                raise ResourceStop('factorial bit preflight')
            numerator=coefficient
            for multiplicity in targets:
                self.work.charge('factorial_calls');part=factorial(multiplicity)
                numerator*=part;self.work.note(part,numerator)
            self.work.charge('factorial_calls');den=factorial(degree)
            self.work.note(den)
            powered=self.work.power(F(denominator),degree)
            assert powered.denominator==1
            den*=powered.numerator;self.work.note(den)
            answer=F(numerator,den);self.work.note(answer)
        self.kernel_cache[key]=answer;return answer

def run_case(case,work_limit=2000000,bit_limit=200000):
    started=perf_counter();work=Work(work_limit,bit_limit);engine=None
    try:
        engine=Kernel(case['gram'],work)
        if case['kind']=='kernel':
            left=normalize_product(case['left'],engine.dimension)
            right=normalize_product(case['right'],engine.dimension)
            phase=perf_counter();answer=engine.kernel(left,right)
            result={'status':'computed','kernel':str(answer),
                    'degree':sum(m for _,m in left),'kernel_seconds':perf_counter()-phase}
        elif case['kind']=='certificate':
            products=[normalize_product(p,engine.dimension) for p in case['products']]
            weights=[F(a) for a in case['weights']]
            if len(products)!=len(weights) or not products:raise ValueError('Nonempty matching products and weights required')
            degrees={sum(m for _,m in p) for p in products}
            if len(degrees)!=1:raise ValueError('All products require common degree')
            degree=degrees.pop()
            if any(a<0 for a in weights):raise ValueError('Negative certificate weight')
            active=[(p,a) for p,a in zip(products,weights) if a]
            work.counts['zero_weights_removed']=len(weights)-len(active)
            lattice=case['kernel_basis'];delta=case['coset']
            if len(lattice)!=engine.dimension or len(delta)!=engine.dimension:
                raise ValueError('Coset dimensions')
            columns=len(lattice[0])
            if any(len(row)!=columns for row in lattice) or any(type(x) is not int for row in lattice for x in row):
                raise ValueError('Integral lattice-kernel matrix required')
            if any(type(x) is not int for x in delta):raise ValueError('Integral coset representative required')
            forms=sorted({form for p,_ in active for form,m in p})
            for form in forms:
                value=sum(x*y for x,y in zip(form,delta));work.charge('oddness_coset_tests')
                work.note(value)
                if value%2!=1:raise ValueError('An active covector is not odd on the coset')
                for j in range(columns):
                    value=sum(form[i]*lattice[i][j] for i in range(engine.dimension))
                    work.charge('oddness_kernel_column_tests');work.note(value)
                    if value%2:raise ValueError('An active covector is not even on the kernel')
            size=len(active);phase=perf_counter();kernel=[[F(0) for _ in range(size)] for _ in range(size)]
            for i,(p,_) in enumerate(active):
                for j in range(i,size):
                    kernel[i][j]=kernel[j][i]=engine.kernel(p,active[j][0])
            kernel_seconds=perf_counter()-phase
            residual=[[(1/active[i][1] if i==j else 0)-kernel[i][j] for j in range(size)] for i in range(size)]
            phase=perf_counter();check=psd(residual,work);psd_seconds=perf_counter()-phase
            mass=sum((a for _,a in active),F(0));threshold=F(case['threshold'])
            if threshold<0:raise ValueError('Nonnegative threshold required')
            threshold_power=work.power(threshold,degree);work.note(mass)
            result={'status':'verified' if check['psd'] else 'rejected','degree':degree,
                    'active_products':size,'kernel':[[str(x) for x in row] for row in kernel],
                    'residual':[[str(x) for x in row] for row in residual],
                    'psd_check':check,'weight_sum':str(mass),'threshold_power':str(threshold_power),
                    'excludes':bool(check['psd'] and mass>threshold_power),
                    'kernel_seconds':kernel_seconds,'psd_seconds':psd_seconds,
                    'unique_active_covectors':len(forms)}
        else:raise ValueError('Unknown case kind')
    except ResourceStop as error:
        result={'status':'incomplete','reason':str(error),'excludes':None}
    except (ValueError,ZeroDivisionError) as error:
        result={'status':'invalid','reason':str(error),'excludes':False}
    result.update(seconds=perf_counter()-started,work=dict(work.counts),
                  instrumented_work=work.used,work_limit=work_limit,bit_limit=bit_limit)
    if engine is not None:
        result['setup_seconds']=engine.setup_seconds;result['kernel_logs']=engine.logs
    return result
