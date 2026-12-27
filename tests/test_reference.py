import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"reference"))
from general_dp import *
x,y,z=sp.symbols("x y z")
count=0
def check(label,A,I,n,expected):
    global count
    ans=A.power(I,n)
    assert A.equal(ans,expected),(label,ans,expected)
    count+=1
    print("PASS",label,flush=True)

# Polynomial oracle: translate and use regular parameter ideals.
for p in [0,2,3,5]:
    A=AffineAlgebra((x,y),p=p)
    for n in [1,2,3]:
        check(f"translated maximal ideal p={p}, n={n}",A,[x+y-1,y-1],n,[(x+y-1)**i*(y-1)**(n-i) for i in range(n+1)])
    check(f"nonmonomial principal p={p}",A,[x+y-1],3,[(x+y-1)**3])
# Characteristic 2: ordinary derivative misses x^2; Hasse derivative does not.
A=AffineAlgebra((x,),p=2)
check("F2 maximal third",A,[x],3,[x**3])
check("F2 (x^2) second",A,[x**2],2,[x**2])
check("F2 (x^2) third",A,[x**2],3,[x**4])
P=PrincipalParts(A,3); w=P.witness(x**2,[x])
assert w is not None and P.verify(x**2,[x],w); count+=1; print("PASS F2 Hasse witness")
# Cusp oracle from homogeneous obstruction sets.
A=AffineAlgebra((x,y),[y**2-x**3])
for n,expected in [(1,[x,y]),(2,[x,y]),(3,[y,x**2]),(4,[x**2,x*y])]:
    check(f"cusp max {n}",A,[x,y],n,expected)
P=PrincipalParts(A,3); w=P.witness(x,[x,y]); assert w is not None and P.verify(x,[x,y],w); count+=1; print("PASS cusp witness")
# Smooth nonlinear presentation is isomorphic to k[x] with y=x^2.
for p in [0,2,3]:
    A=AffineAlgebra((x,y),[y-x**2],p)
    check(f"parabola nonmonomial p={p}",A,[x+y-2,x-1],3,[(x-1)**3])
# Nonreduced dual numbers: char !=2 all operators preserve (x) at order 1,
# at order 2 the k-linear map x -> 1 is differential? triple commutator:
# [delta,x]^2=-2 x delta x, [delta,x]^3=0, so yes.
for p in [0,2,3]:
    A=AffineAlgebra((x,),[x**2],p)
    check(f"dual numbers second p={p}",A,[x],2,[] if p==2 else [x])
    check(f"dual numbers third p={p}",A,[x],3,[])
# Non-domain node: first-order derivations preserve node max ideal.
A=AffineAlgebra((x,y),[x*y])
check("node maximal second",A,[x,y],2,[x,y])
# Product of fields: every differential operator is multiplication (etale).
A=AffineAlgebra((x,),[x*(x-1)])
check("etale product third",A,[x],3,[x])
# Zero/unit across singular rings.
A=AffineAlgebra((x,y),[x*y])
check("zero",A,[],3,[])
check("unit",A,[1],3,[1])
print(f"SUMMARY: {count} passed")
