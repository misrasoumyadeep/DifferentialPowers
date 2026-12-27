needsPackage("DifferentialPowers",FileName=>"DifferentialPowers.m2");
R=QQ[x,y];
I=ideal(x+y-1);
scan(1..4,n->scan(1..3,j->(
    print ("polynomial",n,j);
    A := time dpPower(I,n);
    assert(A==I^n);
)));
S=QQ[a,b];
T=S/ideal(b^2-a^3);
use T;
m=ideal(a,b);
expected={m,m,ideal(b,a^2),ideal(a^2,a*b)};
scan(1..4,n->scan(1..3,j->(
    print ("cusp",n,j);
    A := time dpPower(m,n);
    assert(A==expected#(n-1));
)));
print "BENCHMARK ASSERTIONS PASSED";
