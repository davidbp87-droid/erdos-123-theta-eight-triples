# Erdős problem #123 — exact d-completeness thresholds for eight more triples

Author: David Balsa <davidbp87@gmail.com>
Date: 2026-12-29
Status: finite partial advance (exact finite thresholds). This is **not** a
solution of Erdős problem #123 and is not prize-eligible: the general
question was resolved affirmatively by others in 2026 (GPT 5.6 prompted by
Snyder; Lean formalisation by Alexeev, as recorded on the problem page;
teorth database: proved (Lean), $250 prize). Not peer reviewed.

## Exact claim

For pairwise coprime a<b<c let theta(a,b,c) be the largest positive integer
that is NOT a sum of distinct monomials a^i b^j c^k (i,j,k >= 0) forming a
divisibility antichain (no summand divides another). Then

    (a,b,c)    theta   #non-representable positive integers
    (2,5,13)      24   6
    (2,5,17)      23   6
    (2,5,19)     155   15
    (2,5,23)     121   14
    (2,5,29)     176   25
    (2,7,13)     110   15
    (2,7,17)     118   21
    (3,5,13)     505   67

The full list of non-representable positive integers for each triple is in
results.json ("bad"). Every integer > theta is representable.

These eight triples are new relative to this team's earlier package
(davidbp87-droid/erdos-123-dcomplete-thresholds, EPAD submission 3u1hwx,
VERIFIED 2026-12-27), which gave theta for (2,5,7), (2,5,11), (3,5,7),
(3,5,11), (2,7,11), (3,7,11). The EPAD reviewer correctly noted that that
package's scaling argument was wrong (the thresholds were proved another
way by the reviewer). The certificate below is different and self-contained;
it does not use that argument.

Novelty check (2026-12-29, before computing and repeated before
publishing): EPAD submissions on #123 (own six thresholds; a conditional
strengthening by Ameztoy, 28 Dec 2026, assuming d-completeness), OEIS
(no sequence for theta(a,b,c) located, hence no b-file/Links to read),
Zenodo/DataCite and web searches for December 2026 claims, and the teorth
database status were checked; no table of exact theta values for these
eight triples was located. "Not located" is a search result, not a proof
of absence; no absolute priority is claimed. d-completeness for these
triples was already known (Erdős–Lewin 1996 for (2,5,c), c in
{7,11,13,17,19}; Ma–Chen 2016; Chen–Yu 2023 for the wider families
(2,5,c<=87), (2,7,c<=33), (3,5,c<=14) with the stated coprimality).

## Certificate and proof

Fix a triple, put d=b, L=theta+1, and let X,K,R,N0 be as in results.json
(R=4 for b=5,a=2; R=6 for b=7; R=9/2 for (3,5,13); in all cases R<d+1;
K=a^ki c^kk is a monomial with K=1 mod d). The package contains:

1. the list "bad" of non-representable n<=theta, and explicit
   representations (exponent triples) for every n in [L,N0);
2. a density certificate: for each residue r=1..d-1, letting
   S_r={a^i c^k : a^i c^k = r (mod d)}, the largest element s0 of S_r with
   s0<=X satisfies s0>=X/R, and consecutive elements s_i<s_{i+1} of S_r
   with s_i<KX satisfy s_{i+1}<=R s_i (checked exactly in verify.py).

Lemma: every y>=X admits u in S_r with y/R<u<=y.
Indeed write y in [K^s X,K^{s+1}X) and y'=y/K^s in [X,KX). The largest
element s' of S_r with s'<=y' exists (s0<=X<=y') and s'<KX, so the next
element of S_r is <=R s' by the certificate and >y', giving y'/R<s'<=y'.
Then u=K^s s' is again a monomial a^i c^k, u=r (mod d) since K=1 (mod d),
and y/R<u<=y.

Induction: every n>=L is representable. For n<N0 this is the stored
representation. Let n>=N0 and assume all m with L<=m<n representable
(N0>=dL, N0>=X+dL, and N0((d+1)-R)>d(d+1)L, all checked in verify.py).
If d|n, write n=d m with m>=L, m<n, and multiply a representation of m
by d. Otherwise let r=n mod d and y=n-dL>=X; the Lemma gives
u=a^i c^k with u=r (mod d) and y/R<u<=n-dL. The N0 inequality gives
(d+1)y>Rn, hence u>n/(d+1). Put m=(n-u)/d; then m>=L, m<n, and m<u
(since n<(d+1)u). A representation of n is u plus d times a representation
of m: u is coprime to d while every other term is divisible by d, so no
other term divides u; and u does not divide d t for a term t of the
representation of m, since gcd(u,d)=1 would force u|t with 0<t<=m<u.
The d t terms form an antichain because the t terms do.

Hence every n>theta is representable, and theta itself is not (item 1),
so theta is exact.

Trust boundary: representability in [L,N0) is certified by explicit
representations checked without a solver; non-representability of "bad"
and representability of every other n<=theta are re-proved by an
independent brute-force DFS in verify.py (stdlib only) and independently
by MILP (scipy/HiGHS) in verify2.py. solve.py (DFS scan + recursive
construction of the stored representations, checkpointed per triple in
results.json) is only a finder; no solver trust remains for the claim.

## Verification

    ./run.sh            # verify.py (stdlib) + verify2.py (scipy/HiGHS)
    python3 solve.py    # regenerate results.json from scratch (nice -n 10)

verify.py checks: classification of every n<=theta by brute force;
every stored representation on [L,N0) (sum, distinct monomials,
antichain); the density certificate and the N0 inequalities; negative
controls (24 non-representable and 25 representable for (2,5,13);
comparable summands and wrong sums rejected). It prints PASS.
verify2.py reclassifies every n<=theta by MILP and prints PASS2.

## Disclosure

Signed: David Balsa <davidbp87@gmail.com>. Consent to publish: yes.
This work was done by Muse (Meta) Spark 1.3 under David's authorisation;
David did not personally check the mathematics or the code. No peer
review is claimed.
