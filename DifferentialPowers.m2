-- General differential powers, separate from ToricDifferentialPowers v0.2.
-- Native candidate: requires runtime validation in Macaulay2.
newPackage("DifferentialPowers",
    Version => "0.1",
    Date => "December 27, 2026",
    Headline => "Intrinsic differential powers of ideals in affine algebras",
    Keywords => {"Commutative Algebra"},
    DebuggingMode => false);
needsPackage "Elimination";
export {"dpPower","dpMember","dpWitness","dpVerifyWitness","dpOperators"};

dpPrivCheckIndex = n -> if n<1 then error "positive differential-power index required";
dpPrivRows = M -> flatten entries M;
dpPrivComps = (n,s) -> (
    if s==1 then return {{n}};
    flatten apply(n+1,i -> apply(dpPrivComps(n-i,s-1),a -> prepend(i,a)))
    );
dpPrivMulti = (m,s) -> flatten apply(m+1,j -> dpPrivComps(j,s));
dpPrivMon = (R,b) -> product(#b,i -> R_i^(b#i));
dpPrivMonList = (v,b) -> product(#b,i -> v#i^(b#i));

-- Re-present using ungraded variables to avoid graded module restrictions.
-- Field and zero-variable cases are handled by public methods.
dpPrivContext = R -> (
    if not (instance(R,PolynomialRing) or instance(R,QuotientRing)) then
        error "expected a polynomial ring or its affine quotient over a supported field";
    if not isCommutative R then error "commutative rings only";
    k := coefficientRing R;
    if not (k===QQ or (char k>0 and isField k and instance(k,QuotientRing) and ambient k===ZZ)) then
        error "candidate supports QQ and prime finite fields as coefficient fields";
    s := numgens R;
    if s==0 then error "zero-variable nonfield presentation unsupported";
    S := k[Variables=>s,VariableBaseName=>"dpX",Degrees=>apply(s,i->{})];
    rho := map(R,S,gens R);
    J := ker rho;
    A := S/J;
    toR := map(R,A,gens R);
    fromR := map(A,R,gens A);
    if not all(gens R,f -> toR(fromR(f))==f) then error "presentation roundtrip failed";
    if not all(gens A,f -> fromR(toR(f))==f) then error "presentation roundtrip failed";
    hashTable {"ring"=>A,"S"=>S,"J"=>J,"k"=>k,"s"=>s,"original"=>R,
        "toR"=>toR,"fromR"=>fromR}
    );
-- Coefficient of T^b in f(X+T): valid in every characteristic.
dpPrivTaylor = (f,b,C) -> (
    S := C#"S"; R := C#"ring"; s := C#"s";
    ans := 0_R;
    rho := map(R,S,gens R);
    scan(terms f,term -> (
        if term!=0 then (
            a := first exponents term;
            if all(s,i -> a#i>=b#i) then (
                w := product(s,i -> binomial(a#i,b#i));
                ans=ans+rho((leadCoefficient term)*w*dpPrivMon(S,apply(s,i->a#i-b#i)))
                )
            )
        ));
    ans
    );
dpPrivPresentation = (C,n) -> (
    dpPrivCheckIndex n;
    R := C#"ring"; s := C#"s";
    if binomial(s+n-1,n-1)>160 then error "principal-parts basis cap (160)";
    B := dpPrivMulti(n-1,s); q := #B;
    F := select(dpPrivRows gens(C#"J"),f -> f!=0);
    cols := flatten apply(F,f -> apply(B,a -> apply(B,b -> (
        c := apply(s,i -> b#i-a#i);
        if any(c,i -> i<0) then 0_R else dpPrivTaylor(f,c,C)
        ))));
    cols=select(cols,a -> any(a,x -> x!=0));
    M := if #cols==0 then map(R^q,R^0,0) else transpose matrix cols;
    D := if numColumns M==0 then id_(R^q) else transpose syz transpose M;
    if D*M!=0 or numRows D==0 then error "dual check failed";
    hashTable {"basis"=>B,"relations"=>M,"dual"=>D}
    );
dpPrivJet = (f,P,C) -> transpose matrix {apply(P#"basis",b -> dpPrivTaylor(lift(f,C#"S"),b,C))};
dpPrivIn = (I,C) -> (
    L := dpPrivRows gens I;
    if #L==0 then ideal(0_(C#"ring")) else ideal apply(L,f -> (C#"fromR")(f))
    );
dpPrivOut = (I,C) -> (
    L := dpPrivRows gens I;
    if #L==0 then ideal(0_(C#"original")) else trim ideal apply(L,f -> (C#"toR")(f))
    );

dpPower = method();
dpPower(Ideal,ZZ) := (I,n) -> (
    dpPrivCheckIndex n;
    R0 := ring I;
    if not isCommutative R0 then error "commutative rings only";
    if n==1 or I==ideal(0_R0) or I==ideal(1_R0) then return I;
    C := dpPrivContext R0; R := C#"ring"; S := C#"S"; k := C#"k"; s := C#"s";
    I0 := dpPrivIn(I,C);
    P := dpPrivPresentation(C,n); B := P#"basis"; q := #B;
    D := P#"dual"; t := numRows D;
    F := select(dpPrivRows gens I0,f -> f!=0);
    E := matrix apply(t,i -> flatten apply(t,j -> apply(F,f -> if i==j then -f else 0_R)));
    Z := syz(D|E);
    N := if numColumns Z==0 then map(R^q,R^0,0) else
        submatrix(Z,toList(0..(q-1)),toList(0..(numColumns Z-1)));
    if any(dpPrivRows(D*N),v -> v % I0 != 0) then error "preimage check failed";
    K := k[Variables=>2*s,VariableBaseName=>"dpW",Degrees=>apply(2*s,i->{}),MonomialOrder=>Eliminate s];
    left := apply(s,i -> K_i); right := apply(s,i -> K_(s+i));
    ell := map(K,S,left); rho := map(K,S,right);
    diffs := apply(s,i -> right#i-left#i);
    FJ := dpPrivRows gens(C#"J");
    Nlift := apply(numColumns N,j -> sum(q,i ->
        ell lift(N_(i,j),S)*dpPrivMonList(diffs,B#i)));
    allRelations := join(apply(FJ,f -> ell f),apply(FJ,f -> rho f),Nlift);
    H := ideal allRelations+(ideal diffs)^n;
    elim := selectInSubring(1,gens gb H);
    back := map(R,K,join(apply(s,i->0_R),gens R));
    EL := dpPrivRows elim;
    ans := if #EL==0 then ideal(0_R) else trim ideal apply(EL,f -> back f);
    result := dpPrivOut(ans,C);
    if not isSubset(I^n,result) or not isSubset(result,I) then error "differential power sanity check failed";
    result
    );

-- A witness is bound to the actual original ring and input element.
-- Store coefficients in original ring so re-presentation need not use same ring object.
dpWitness = method();
dpWitness(RingElement,Ideal,ZZ) := (f,I,n) -> (
    dpPrivCheckIndex n;
    if ring f =!= ring I then error "element/ideal ring mismatch";
    C := dpPrivContext ring I;
    P := dpPrivPresentation(C,n); D := P#"dual";
    f0 := (C#"fromR")(f); I0 := dpPrivIn(I,C);
    vals := D*dpPrivJet(f0,P,C);
    for i from 0 to (numRows D-1) do (
        if vals_(i,0) % I0 !=0 then return hashTable {
            "ring"=>ring I,"ideal"=>I,"element"=>f,"index"=>n,
            "coefficients"=>apply(numColumns D,j -> (C#"toR")(D_(i,j))),
            "image"=>(C#"toR")(vals_(i,0))}
        );
    null
    );
dpMember = method();
dpMember(RingElement,Ideal,ZZ) := (f,I,n) -> (
    dpPrivCheckIndex n;
    if ring f =!= ring I then error "element/ideal ring mismatch";
    if n==1 or I==ideal(0_(ring I)) or I==ideal(1_(ring I)) then return f % I==0;
    dpWitness(f,I,n)===null
    );
dpVerifyWitness = method();
dpVerifyWitness(HashTable,RingElement,Ideal,ZZ) := (W,f,I,n) -> (
    dpPrivCheckIndex n;
    if ring f =!= ring I or W#"ring" =!= ring I or W#"ideal"!=I or W#"element"!=f or W#"index"!=n then return false;
    C := dpPrivContext ring I;
    P := dpPrivPresentation(C,n);
    if #(W#"coefficients")!=#(P#"basis") then return false;
    if not all(W#"coefficients",a -> ring a===ring I) then return false;
    v := matrix {apply(W#"coefficients",a -> (C#"fromR")(a))};
    if v*(P#"relations")!=0 then return false;
    val := (v*dpPrivJet((C#"fromR")(f),P,C))_(0,0);
    (C#"toR")(val)==W#"image" and val % dpPrivIn(I,C)!=0
    );
-- The rows give all k-linear differential operators of order <= n-1.
-- The basis consists of difference monomials; coefficients in the working ring.
dpOperators = method();
dpOperators(Ring,ZZ) := (R,n) -> (
    C := dpPrivContext R;
    P := dpPrivPresentation(C,n);
    hashTable {"basis"=>P#"basis","relations"=>P#"relations","dual"=>P#"dual","context"=>C}
    );
