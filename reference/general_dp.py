"""Exact general principal-parts reference. QQ and prime finite fields.
Return generators of the polynomial preimage of the ideal, including J.
SymPy quotient module computations, not a test of Macaulay2 syntax.
"""
from itertools import product
from math import comb
import sympy as sp

def comps(n,s):
    if s==0:
        if n==0: yield ()
    elif s==1: yield (n,)
    else:
        for i in range(n+1):
            for a in comps(n-i,s-1): yield (i,)+a

def mon(x,a): return sp.prod(t**e for t,e in zip(x,a))

class AffineAlgebra:
    def __init__(self,x,J=(),p=0):
        self.x=tuple(x); self.J=tuple(map(sp.sympify,J))
        if not self.x or len(set(self.x))!=len(self.x): raise ValueError("distinct nonempty variables required")
        if p!=0 and not sp.isprime(p): raise ValueError("p must be zero or prime")
        self.k=sp.QQ if p==0 else sp.GF(p)
        self.gJ=self.gb(self.J)
        if self.gJ.reduce(sp.Integer(1))[1]==0: raise ValueError("zero algebra excluded in reference")
        self.A=self.k.old_poly_ring(*self.x,order="grevlex")
        self.R=self.A.quotient_ring(self.A.ideal(*self.J)) if self.J else self.A
    def gb(self,G): return sp.groebner(list(G),*self.x,domain=self.k,order="grevlex")
    def ideal(self,I): return self.gb([*self.J,*I])
    def equal(self,I,J):
        a,b=self.ideal(I),self.ideal(J)
        return all(b.reduce(f.as_expr())[1]==0 for f in a.polys) and all(a.reduce(f.as_expr())[1]==0 for f in b.polys)
    def power(self,I,n):
        if isinstance(n,bool) or not isinstance(n,int) or n<1: raise ValueError("positive integer index required")
        I=list(I); G=self.ideal(I)
        if n==1 or self.equal(I,[]) or G.reduce(sp.Integer(1))[1]==0: return [f.as_expr() for f in G.polys]
        P=PrincipalParts(self,n)
        return P.power(I)
    def witness(self,f,I,n): return PrincipalParts(self,n).witness(f,I)

class PrincipalParts:
    def __init__(self,A,n):
        if isinstance(n,bool) or not isinstance(n,int) or n<1: raise ValueError("positive integer index required")
        self.A=A; self.R=A.R; self.n=n; self.s=len(A.x)
        if comb(self.s+n-1,n-1)>160: raise RuntimeError("principal-parts cap")
        self.B=tuple(b for i in range(n) for b in comps(i,self.s)); self.q=len(self.B)
        R=self.R
        self.rel=[]
        for f in A.J:
            j=self.jet(f)
            for a in self.B:
                col=tuple(j.get(tuple(v-u for u,v in zip(a,b)),R.zero) for b in self.B)
                if any(v!=R.zero for v in col): self.rel.append(col)
        if not self.rel:
            self.D=tuple(tuple(R.one if i==j else R.zero for j in range(self.q)) for i in range(self.q))
        else:
            cols=[[a[j] for a in self.rel] for j in range(self.q)]
            self.D=tuple(tuple(v) for v in R.free_module(len(self.rel)).submodule(*cols).syzygy_module().gens)
        if not self.D or any(self.dot(v,w)!=R.zero for v in self.D for w in self.rel): raise ArithmeticError("dual check")
    def dot(self,v,w): return sum((a*b for a,b in zip(v,w)),self.R.zero)
    def jet(self,f):
        A=self.A; x=A.x
        terms=sp.Poly(f,*x,domain=A.k).terms()
        return {b:self.R.convert(sp.Add(*(c*sp.prod(comb(a_i,b_i) for a_i,b_i in zip(a,b))*mon(x,tuple(a_i-b_i for a_i,b_i in zip(a,b))) for a,c in terms if all(a_i>=b_i for a_i,b_i in zip(a,b))))) for b in self.B}
    def witness(self,f,I):
        j=self.jet(f); G=self.A.ideal(I)
        for v in self.D:
            value=self.R.to_sympy(self.dot(v,[j[b] for b in self.B]))
            if G.reduce(value)[1]!=0: return tuple(self.R.to_sympy(c) for c in v),value
        return None
    def verify(self,f,I,w):
        A=self.A; v,value=w
        if len(v)!=self.q: return False
        # Independent direct expansion, rather than binomial jet generation.
        T=tuple(sp.Dummy('T') for _ in A.x)
        def evaluate(g):
            p=sp.Poly(sp.expand(g),*T)
            return sum(c*p.coeff_monomial(b) for c,b in zip(v,self.B))
        change=dict(zip(A.x,[a+b for a,b in zip(A.x,T)]))
        for g in A.J:
            for b in self.B:
                if A.gJ.reduce(sp.expand(evaluate(g.xreplace(change)*mon(T,b))))[1]!=0: return False
        actual=evaluate(sp.sympify(f).xreplace(change))
        return A.gJ.reduce(sp.expand(actual-value))[1]==0 and A.ideal(I).reduce(sp.expand(actual))[1]!=0
    def power(self,I):
        A=self.A; R=self.R; t=len(self.D)
        cols=[[v[j] for v in self.D] for j in range(self.q)]
        for i in range(t):
            for g in I:
                cols.append([-R.convert(g) if i==j else R.zero for j in range(t)])
        syz=R.free_module(t).submodule(*cols).syzygy_module()
        N=[tuple(v[:self.q]) for v in syz.gens]
        G=A.ideal(I)
        if any(G.reduce(R.to_sympy(self.dot(v,w)))[1]!=0 for v in self.D for w in N): raise ArithmeticError("preimage check")
        x=A.x; y=tuple(sp.Dummy('Y') for _ in x); d=tuple(b-a for a,b in zip(x,y))
        eqs=[*A.J,*(f.xreplace(dict(zip(x,y))) for f in A.J)]
        eqs += [mon(d,b) for b in comps(self.n,self.s)]
        eqs += [sum(R.to_sympy(c)*mon(d,b) for c,b in zip(w,self.B)) for w in N]
        gb=sp.groebner(eqs,*x,*y,domain=A.k,order="lex")
        out=[f.as_expr().xreplace(dict(zip(y,x))) for f in gb.polys if not f.as_expr().has(*x)]
        ans=A.ideal(out)
        # Check both universal inclusion bounds.
        if any(G.reduce(f.as_expr())[1]!=0 for f in ans.polys): raise ArithmeticError("not contained in I")
        if any(ans.reduce(sp.prod(gs))[1]!=0 for gs in product(I,repeat=self.n)): raise ArithmeticError("I^n not contained")
        return [f.as_expr() for f in ans.polys]
