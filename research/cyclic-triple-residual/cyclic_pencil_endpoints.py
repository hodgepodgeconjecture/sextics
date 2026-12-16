"""Exact endpoint Hilbert dimension cuts at 109 and the two-parameter rectangle."""
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix
import sympy as sp

from cyclic_elliptic_quartics import CurveChart
from small_denominator_bound import echelon, monomials, polynomial

PRIME = 109


def quotient_map(rows, width):
    """Give earlier basis elements priority so old monomials remain lifts."""
    if not len(rows):
        return np.eye(width,dtype=int),list(range(width))
    matrix,cols = echelon(np.array(rows)[:,::-1],reduced=True,prime=PRIME)
    pivots = [width-1-i for i in cols]
    free = [i for i in range(width) if i not in pivots]
    q = np.eye(width,dtype=int)[:,free]
    q[pivots] = -matrix[:len(pivots),::-1][:,free] % PRIME
    return q,free


class LocalAlgebra:
    """Quotient of a polynomial ring, with row-vector multiplication matrices."""
    def __init__(self,n,terms=None,operators=None):
        self.n = n
        self.terms = [(0,)*n] if terms is None else terms
        self.size = len(self.terms)
        self.x = np.zeros((n,1,1),int) if operators is None else operators
        self.products = None

    def tables(self):
        if self.products is None:
            @lru_cache(None)
            def multiply_by_term(e):
                if not any(e):
                    return csr_matrix(np.eye(self.size,dtype=int))
                i = next(i for i,a in enumerate(e) if a)
                prev = list(e)
                prev[i] -= 1
                mat = multiply_by_term(tuple(prev)) @ csr_matrix(self.x[i])
                mat.data %= PRIME
                mat.eliminate_zeros()
                return mat
            self.products = [multiply_by_term(e) for e in self.terms]
        return self.products

    def prolong(self):
        """From R/I to R/(maximal ideal times I), before imposing the equations."""
        terms = self.terms.copy()
        index = {e:j for j,e in enumerate(terms)}
        targets = []
        for i in range(self.n):
            border = []
            for e in self.terms:
                new = list(e)
                new[i] += 1
                new = tuple(new)
                if new not in index:
                    index[new] = len(terms)
                    terms.append(new)
                border.append(index[new])
            targets.append(border)
        width = len(terms)
        relations = []
        for i,j in combinations(range(self.n),2):
            block = np.zeros((self.size,width),int)
            block[:,targets[i]] += self.x[j]
            block[:,targets[j]] -= self.x[i]
            relations.extend(block % PRIME)
        q,keep = quotient_map(relations,width)
        assert keep[:self.size] == list(range(self.size))
        projection = np.zeros((width,self.size),int)
        projection[0,0] = 1
        for i,border in enumerate(targets):
            projection[border] = self.x[i]
        operators = np.array([projection[keep] @ q[border] % PRIME for border in targets])
        return LocalAlgebra(self.n,[terms[j] for j in keep],operators)

    def quotient(self,rows):
        q,keep = quotient_map(rows,self.size)
        return LocalAlgebra(self.n,[self.terms[i] for i in keep],
                            self.x[:,keep,:] @ q % PRIME),q


class Incidence:
    """Coefficients of F minus 60 monomial multiples of the two graph quadrics."""
    def __init__(self,chart):
        self.chart = chart
        sextics = list(monomials(6,4))
        self.index = {m:i for i,m in enumerate(sextics)}
        self.rules = []
        self.columns = []
        self.which = []
        for row,e in enumerate(sextics):
            i = next((j for j in (0,1) if e[j]>=2),None)
            if i is None:
                continue
            base = np.array(e)
            base[i] -= 2
            a,b = chart.line[2*i:2*i+2]
            self.rules.append((row,self.index[tuple(base+[0,0,2,0])],
                               self.index[tuple(base+[0,0,0,2])],a,b))
            self.columns.append([self.index[tuple(base+f)] for f in chart.quad])
            self.which.append(i)
        self.columns = np.array(self.columns)
        assert len(sextics)==84 and len(self.rules)==60
        self.jacobian = self.linearize()
        order = list(range(24,84))+list(range(24))
        _,positions = echelon(self.jacobian[:,order],prime=PRIME)
        self.pivots = [order[j] for j in positions]
        assert self.pivots[:60]==order[:60]
        self.free = [j for j in range(24) if j not in self.pivots]
        self.rows = echelon(self.jacobian.T,prime=PRIME)[1]
        self.remaining = [j for j in range(84) if j not in self.rows]
        minor = self.jacobian[self.rows][:,self.pivots]
        eye = np.eye(len(self.rows),dtype=int)
        self.inverse = echelon(np.c_[minor,eye],reduced=True,prime=PRIME)[0][:,len(eye):]
        assert np.array_equal(self.inverse @ minor % PRIME,eye)

    def evaluate(self,algebra,values):
        one = np.zeros(algebra.size,int)
        one[0] = 1
        def multiplication(v):
            terms = [int(v[j])*algebra.tables()[j] for j in np.flatnonzero(v)]
            if not terms:
                return csr_matrix((algebra.size,algebra.size),dtype=int)
            result = sum(terms[1:],terms[0])
            result.data %= PRIME
            result.eliminate_zeros()
            return result
        s,t,m,w = (0,2,3,1) if self.chart.nongraph else (0,1,2,3)
        half = pow(2,-1,PRIME)
        basis = np.eye(4,dtype=int)
        def fixed(entries):
            return {tuple(basis[i]):c*one % PRIME for i,c in entries}
        def moving(start):
            return dict(zip(self.chart.linear,values[start:start+4]))
        i,j = sorted({1,3,4}-{self.chart.axis})
        sub = {0:moving(20),2:moving(16),5:fixed([(w,1)]),self.chart.axis:fixed([(m,1)]),
               i:fixed([(s,half),(t,half)]),j:fixed([(s,half),(t,-half)])}
        if self.chart.infinity:
            sub[2],sub[self.chart.axis] = sub[self.chart.axis],sub[2]
        operators = {i:{e:multiplication(v) for e,v in f.items() if v.any()} for i,f in sub.items()}
        result = np.zeros((84,algebra.size),int)
        for exponent,c in polynomial.items():
            form = {(0,0,0,0):one*int(c)*pow(7,-1,PRIME) % PRIME}
            for i,power in enumerate(exponent):
                for _ in range(power):
                    next_form = {}
                    for e,operator in operators[i].items():
                        for term,v in form.items():
                            ix = tuple(x+y for x,y in zip(e,term))
                            next_form[ix] = next_form.get(ix,0)+operator.T @ v
                    form = {ix:v % PRIME for ix,v in next_form.items() if np.any(v % PRIME)}
            for e,v in form.items():
                result[self.index[e]] += v
        for n,(i,j,k,a,b) in enumerate(self.rules):
            coeff = values[24+n]
            result[i] -= coeff
            result[j] += a*coeff
            result[k] += b*coeff
        for i in (0,1):
            ids = np.flatnonzero(np.array(self.which)==i)
            for j in range(8):
                coeff = values[24+ids] @ multiplication(values[8*i+j])
                np.add.at(result,self.columns[ids,j],coeff)
        return result % PRIME

    def linearize(self):
        base = LocalAlgebra(1)
        vals = np.zeros((84,1),int)
        f = self.evaluate(base,vals)
        matrix = np.zeros((84,60),int)
        for n,(i,j,k,a,b) in enumerate(self.rules):
            matrix[i,n] += 1
            matrix[j,n] -= a
            matrix[k,n] -= b
        reduced,pivots = echelon(np.c_[matrix,f],reduced=True,prime=PRIME)
        assert pivots==list(range(60))
        vals[24:,0] = reduced[:60,-1]
        self.seed = vals
        assert not self.evaluate(base,vals).any()
        dual = base.prolong()
        vals = np.pad(vals,((0,0),(0,1)))
        directions = []
        for i in range(24):
            vals[i,1] = 1
            directions.append(self.evaluate(dual,vals)[:,1])
            vals[i,1] = 0
        return np.c_[np.array(directions).T,-matrix] % PRIME

    def dimensions(self,cuts=1):
        n = len(self.free)-cuts
        if n==0:
            return [1,0]
        assert n>0
        vectors = [[3,7,4,11,19][:n]]
        if cuts==2:
            vectors.insert(0,[13,17,23,31,7][:n])
        section = np.vstack([*vectors,np.eye(n,dtype=int)])
        algebra = LocalAlgebra(n)
        values = self.seed
        sizes = [1]
        for degree in range(1,24):
            ext = algebra.prolong()
            lift = np.pad(values,((0,0),(0,ext.size-algebra.size)))
            if degree==1:
                for j in range(n):
                    lift[self.free] += section[:,j,None]*ext.x[j,0]
            residual = self.evaluate(ext,lift)
            correction = self.inverse @ residual[self.rows] % PRIME
            lift[self.pivots] = (lift[self.pivots]-correction) % PRIME
            residual = (residual-self.jacobian[:,self.pivots] @ correction) % PRIME
            assert not residual[self.rows].any()
            next_ring,q = ext.quotient(residual[self.remaining])
            values = lift @ q % PRIME
            sizes.append(next_ring.size-algebra.size)
            if sizes[-1]==0:
                assert not self.evaluate(next_ring,values).any()
                return sizes
            algebra = next_ring
        raise AssertionError(('nonterminal section',sizes))


def representatives():
    p = PRIME
    g = lambda x,y:(x+y)*(x*x+14*x*y+y*y)*pow(32,-1,p) % p
    du = lambda x,y:3*(x*x+10*x*y+5*y*y)*pow(32,-1,p) % p
    # One place of the quadratic ratio field. Include every possible t above it.
    r = 4
    assert (5*r*r+6*r+5)%p==0
    u,v = du(1,r),du(r,1)
    b = 23
    assert (b**3*g(1,r)+1)%p==0
    ts = [t for t in range(p) if (t**3*g(v,-u)+1)%p==0]
    assert len(ts)==3
    for t in ts:
        yield False,(t*v%p,b,-t*u%p,b*r%p)
    # U/V=-1 or a root of U^2+14U+1. The other cube-root coordinate
    # in W/Y is conjugate under the fixed diagonal symmetry.
    for a in (80,p-1):
        assert g(a,1)==0 and (46**3+1)%p==0
        yield True,(a,0,0,46)


def rectangle_identity():
    u,v,T,x,y,w = sp.symbols('u v T x y w')
    coordinates = (u,v,T,x,y,w)
    fixed = sum(sp.Rational(c,7)*sp.prod(t**i for t,i in zip(coordinates,e))
                for e,c in polynomial.items())
    a,b = sp.symbols('a b')
    ell = a*T+b*w
    section = v**6+x**6+T**6+w**6+ell**6+sp.Rational(5,7)*ell**3*T**3
    assert sp.expand(fixed.subs({y:0,u:ell})-section)==0


def verify():
    rectangle_identity()
    for infinity in (False,True):
        for axis in (1,3,4):
            lengths = []
            for nongraph,line in representatives():
                chart = CurveChart(line,axis,prime=PRIME,beta=0,infinity=infinity,nongraph=nongraph)
                cuts = 2 if infinity and axis==4 and nongraph else 1
                dims = Incidence(chart).dimensions(cuts)
                lengths.append((cuts,sum(dims)))
            print('Infinity',infinity,'axis',axis,'(cuts,length)',lengths,flush=True)


if __name__=='__main__':
    verify()
