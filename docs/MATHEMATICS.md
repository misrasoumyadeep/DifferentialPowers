# Exact general algorithm

Let k be a field, R=k[X_1,...,X_s]/J, I any ideal and n>=1. All differential powers are relative to k. Put A=R tensor_k R, Delta=ker(mu:A->R), P=A/Delta^n, and j(f)=1 tensor f mod Delta^n. Use the left R-module structure of P.

1. The unique left-linear extension of a k-linear map delta:R->R is F(r tensor s)=r delta(s). Acting on products of n diagonal differences corresponds to n iterated commutators; thus F descends to P iff delta has differential order <=n-1. This proves D^{n-1}(R/k)=Hom_R(P,R), with delta=F∘j.

2. With T=Y-X, P=R[T]/((T)^n,f(X+T): f in generators of J). The monomials T^b with |b|<n form a basis of the truncated polynomial algebra before the f relations. Multiply each f(X+T) by EVERY such T-monomial and truncate. These columns generate the complete relation module because any multiplier reduces to a linear combination of those monomials over R. The coefficient at T^b in a monomial X^a is binomial(a,b) X^{a-b}, zero unless b<=a. This Hasse formula avoids division by factorials and works in positive characteristic.

3. With presentation matrix M, dual generators are the rows D from the transpose of syz(M^t) over R. Verify DM=0. These generate ALL left-linear maps P->R, by exact kernel computation, not just selected derivations. Necessity and sufficiency for j(f) follow from testing all rows against I.

4. Define K={p in P:F(p) in I for every F in Hom_R(P,R)}. It is a left R-submodule. Right multiplication by j(r) is left-linear, hence p->F(p j(r)) is again in Hom_R(P,R); K is also stable under right multiplication, and therefore is an ideal of the commutative ring P. If D has t rows and E contains minus each generator of I in each row separately, the projection of syz([D|E]) onto the first q coordinates is exactly the inverse image of K in R^q. Check D times these projected columns lies in I^t.

5. Lift the projected generators to k[X,Y] using T=Y-X. Add J(X), J(Y), and all degree-n products of differences. This gives precisely the inverse image of K: the projected generators span K as a left module, and K is already an ideal. A lex/block-elimination Groebner basis contracting to k[Y], followed by mapping Y to the original generators, gives j^{-1}(K), which is I^{<n>} by step 3. No monomialization is applied. Identity and iterated product commutators imply I^n subset I^{<n>} subset I; code checks these bounds.

6. For arbitrary f, the values of the dual generators on j(f) are its jet column multiplied by D. Any value outside I supplies a functional witness. Verify its defining relations and image directly. A negative witness proves nonmembership; inability to compute due to resources is not evidence of membership.

Every argument applies without normality, reducedness, homogeneity, or a monomial assumption. For finite presentations over computable fields with exact syzygy and Groebner algorithms, all the mathematical stages terminate in principle. Runtime and memory can be prohibitive; the implemented cap intentionally aborts rather than returning an unverified answer. The method extends abstractly to relative differential operators over more general bases, but the current software does not implement arbitrary base rings or arbitrary local/completed algebras.

## Prior art

The general principal-parts identity is standard mathematics. The 2024 REU report Differential Powers in Semigroup and Polynomial Rings, section 8, implements a characteristic-zero polynomial ring recursive Jacobian algorithm. This general quotient-ring engine is a distinct algorithmic target, but priority or computational superiority has not been established. No prior source code was copied into this candidate. Original generalization of the existing toric package's principal-parts module/contraction approach.
