"""Independent finite-dimensional oracle: use iterated commutators, not jets."""
import sys,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"reference"))
from general_dp import *
from sympy.polys.matrices import DomainMatrix
x,y=sp.symbols("x y")
def ns(M,k):
    return DomainMatrix.from_Matrix(M).convert_to(k).nullspace().to_Matrix()
def rank(M,k):
    return DomainMatrix.from_Matrix(M).convert_to(k).rank()
def vecmat(M): return sp.Matrix(list(M))
def run(A,B,I,n):
    k=A.k; d=len(B); x=A.x
    def coordinates(f,G):
        r=G.reduce(sp.expand(f))[1]
        return sp.Matrix([sp.Poly(r,*x,domain=k).coeff_monomial(b) for b in B])
    def V(f): return coordinates(f,A.gJ)
    assert all(V(b)==sp.eye(d)[:,i] for i,b in enumerate(B))
    T=[sp.Matrix.hstack(*(V(a*b) for b in B)) for a in x]
    E=[sp.eye(d)[:,i]*sp.eye(d)[j,:] for i in range(d) for j in range(d)]
    def comm(U,L): return U*L-L*U
    blocks=[]
    for seq in product(T,repeat=n):
        cols=[]
        for e in E:
            a=e
            for L in seq: a=comm(a,L)
            cols.append(vecmat(a))
        blocks.append(sp.Matrix.hstack(*cols))
    D=ns(sp.Matrix.vstack(*blocks),k)
    # Annihilator of vector subspace I, computed independently as span of B*I.
    def ideal_space(gens):
        return sp.Matrix.hstack(*(V(b*g) for b in B for g in gens)) if gens else sp.zeros(d,0)
    Ann=ns(ideal_space(I).T,k)
    rows=[]
    for row in D.tolist():
        L=sp.Matrix(d,d,row)
        rows.append(Ann*L)
    C=sp.Matrix.vstack(*rows) if rows else sp.zeros(0,d)
    expected_dim=d-rank(C,k)
    computed=A.power(I,n)
    Vc=ideal_space(computed)
    assert rank(Vc,k)==expected_dim,(I,n,computed,expected_dim)
    assert rank(C*Vc,k)==0,(I,n,computed)
    print("PASS finite commutator oracle",A.k,A.J,I,n,"dimension",expected_dim,flush=True)
count=0
for p in [0,2,3]:
    A=AffineAlgebra((x,y),[x*x-y,x*y,y*y],p)
    for I in [[x+y],[y],[x-1]]:
        for n in [1,2,3]:
            run(A,[1,x,y],I,n); count+=1
    A=AffineAlgebra((x,y),[x*x,y*y,x*y],p)
    for I in [[x+y],[x]]:
        for n in [2,3]:
            run(A,[1,x,y],I,n); count+=1
print("SUMMARY:",count,"independent finite commutator comparisons passed.")
