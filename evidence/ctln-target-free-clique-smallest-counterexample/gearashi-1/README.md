# Eleven missing directed edges are necessary and sufficient

Consider a CTLN with legal parameters and uniform positive input. Count the
missing ordered edges **inside the active support**, excluding loops. Every
linearly stable nonclique fixed point has at least **11** such missing edges,
regardless of the number of neurons. A pair missing both directions counts
twice. Geneson’s six-neuron example attains 11.

This gives a second proof of the minimum order **6**, the quantity encoded by
the final interval. At the standard weights the program separately verifies
a nine-neuron example. It does not prove minimality at those fixed weights.

## How to reproduce

Run `python3 -I run.py` with Python 3.12. Only the standard library is needed.
Require exit code zero and a final line giving the interval ["6", "6"].
Every calculation uses integers or exact fractions. No graph file, numerical
eigensolver, floating-point tolerance or random search is involved.

## From equilibria to missing edges

Any support restricts to a full-support equilibrium on its induced graph with
the same active Jacobian. A clique of size n has common activity
θ / [1 + (n−1)(1−ε)]. An outside target therefore receives net input
θε / [1 + (n−1)(1−ε)] > 0 and cannot be inactive. It suffices to analyze
positive equilibria on a nonclique. The empty support is impossible since θ > 0.

Let N be the zero-diagonal missing-edge matrix, with N[i,j] = 1 precisely when
j → i is missing for i ≠ j. Let J be the all-ones matrix. Define

    t = 1 + δ/ε,    s = (1−ε)/ε,    A = (I−W)/ε = I + tN + sJ.

Legality gives t > 2, s > 0 and s(t−2) > 1. A stable positive equilibrium
implies that A has eigenvalues of strictly positive real part and that
Au = 1 has a componentwise positive solution (1 denotes the vector of ones).
Then (I+tN)u = λ1 where λ = 1−s sum(u) > 0 by the positive diagonal.
The determinant lemma gives det(I+tN) = λ det(A) > 0.
Consequently y = u/λ satisfies

    y_i + t sum_{j in R_i} y_j = 1,     R_i = {j : N[i,j] = 1},

and each component of adj(I+tN)1 is strictly positive.

If L is the number of missing arcs and D counts pairs missing in both
directions, summing the principal minors of order two gives

    [z^(n−2)] det(zI+A) = binom(n,2)(1+2s) − st L − t² D.

This must be positive. Indeed, real roots and complex conjugate pairs in the
open left half-plane give linear and quadratic factors with positive
coefficients. As st > 1+2s, we have L < binom(n,2). Once L ≤ 10 is excluded,
n ≤ 5 is excluded too. This also explains the lower endpoint calculation in
the program, which uses only the weaker necessary condition binom(n,2) > 10.

## Reducing all orders to a finite enumeration

Suppose 1 ≤ L ≤ 10. A zero row gives y_i = 1. Every vertex j that occurs
in some R_i has y_j < 1/t, so a zero row forces a zero column. Set aside
all K such vertices. The remaining m vertices form the core, with every row
nonempty and 2 ≤ m ≤ 10. Write N₀ for its matrix. The positivity tests
above apply unchanged to N₀ because the removed block of I+tN is the identity.

Call a row with one missing input a singleton, and call its unique input its
parent. A cycle of singleton rows cannot occur. In cycle-first order the
corresponding rows of N have the form [P 0] for a cyclic permutation P.
For a cycle of length ℓ ≥ 2, take a nontrivial ℓ-th root of unity ω nearest
to −1, so Re(ω) ≤ −1/2. A left eigenvector of P for ω sums to zero. Extend
by zeros to obtain a left eigenvector of A for 1+tω, which has negative
real part. Thus every parent chain ends at a row of degree at least two.

The routine `cores` numbers the r rows of degree at least two first, in
nonincreasing degree order. Here 1 ≤ r ≤ min(m,10−m). Label the remaining
rows breadth first by scanning the assigned vertices in order and appending
their singleton children. Each singleton parent has smaller index than the
child, and the parent list is nondecreasing. Conversely, the routine tries
every such list and every loopless choice of inputs for the first r rows
with at most ten total arcs. This covers each possible core at least once.
Ties and isomorphic copies do not affect the test.

Two immediate exclusions in `possible` follow from the y equations.

* If k belongs to R_i and R_k is contained in R_i, then the left side of
  equation i is at least y_i + t y_k + t sum_{j in R_k} y_j > 1.
  The term y_k is counted separately because k is absent from R_k.
* If R_h = {j} and h itself occurs as an input, then y_h < 1/t, so
  y_j > (t−1)/t² > 1/(2t). Two distinct such j in the same row are impossible.

## Exact polynomial tests

For the core compute a(t) = det(I+tN₀) and v(t) = adj(I+tN₀)1.
The code uses Newton identities on the traces of N₀^k and multiplies a(t)
by the formal series ∑(−t)^k N₀^k 1 through degree m−1 to recover v.
Every required polynomial must have some positive coefficient after t = 2+u
since it must be positive somewhere at u > 0. This is only a necessary test.

For speed, each nonnegative row of N₀^k is packed as digits in base 2^40.
Its row sum is at most 9^10 < 2^40−1. There are no carries and reducing the
packed integer modulo 2^40−1 recovers that sum exactly. Equal tuples of traces
and sorted vertex walk sequences give identical a and the same multiset of v
components, so processing each tuple once is sufficient.

Stability of A implies positive stability of

    B = (2/t) A + (1−2/t) I = I + 2N + bJ,   b = 2s/t > 0.

Only stability is transferred. The positivity test used the original t.
We now allow *all* b > 0. Put Y = z+1. Define the core polynomials

    P = det(YI + 2N₀) = Y^m a(2/Y),
    H = 1ᵀ adj(YI + 2N₀)1 = Y^(m−1) sum_i v_i(2/Y).

The rank-one determinant identity applied to the core and K isolated
missing-edge vertices gives

    det(zI+B) = Y^(K−1) F,      F = Y P + b Y H + c P,      c = bK.

This polynomial identity follows first for invertible blocks, then everywhere.
For K = 0, F has an extra harmless factor Y. Removing any common powers of Y
leaves the same strict Hurwitz test, since Y has root −1. The routine
`pencil` strips these factors and expands at Y = z+1. Identical coefficient
triples for 1, b and c yield identical remaining tests.

For descending coefficients p₀,...,p_q, strict Hurwitz stability requires
all coefficients positive and all leading minors of the matrix with entries
p_(2j+1−i) positive (zero-based indices, zero outside the coefficient list).
The first minor is p₁ and the last is p_q times the preceding one.
The remaining minors are expanded along the last column with exact sparse
integer arithmetic in b and c.

If any required polynomial has only nonpositive coefficients the case is
excluded. Otherwise substitute c=bK. For K ≥ 25 the program checks that some
required polynomial has all coefficients nonpositive in b and K−25.
For each integer K from 0 through 24, it recursively covers b > 0. Substitute
b = 1+u or b = 1/(1+u) with u > 0. On the second branch multiply each
polynomial by (1+u) to its degree, a positive factor, implemented by reversal
then translation. The common boundary b=1 is checked by summing coefficients
before branching. Polynomials with no negative coefficient may be dropped
from this necessary test. At the depth limit an unresolved case aborts the
run. The number 25 and depth limit 8 are computational choices, with no
assumption that an untested range is safe.

The traversal yields 867,224 cases, of which 409,498 pass the two structural
tests. After the necessary positivity filter and merging equivalent polynomial
data, 2,609 cases are excluded directly and 12 require the extra sign tests.
These are traversal counts, not isomorphism-class counts.

## Witnesses, θ = 1 and full support

Bit j of mask i marks a missing j → i. All other off-diagonal arcs are present.

| n | ε | δ | Masks |
|---|---|---|---|
| 6 | 1/41 | 16/615 | 8, 8, 24, 48, 33, 22 |
| 9 | 1/4 | 1/2 | 160, 24, 290, 128, 320, 130, 10, 272, 10 |

The program constructs M = scale·(I−W) directly. It checks all nonempty
principal determinants and all uniform-input column replacements for
nonvanishing. It solves the full system by Cramer's rule and verifies the
residual and strict positivity. The characteristic coefficients of det(zI+M)
are sums of principal minors. All leading Hurwitz determinants must be
positive. Scaling by a positive factor preserves the signs of real parts.
There are no off-support inequalities for these two witnesses.

## Prior work and scope

[Geneson](https://arxiv.org/abs/2607.21396) supplied the six-neuron topology.
[PR #5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/5)
already certified the minimum order. The six-neuron row encoding and weights
come from [PR #252](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/252),
the nine-neuron example from [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54).
[PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138)
uses the singleton input bound at fixed weights, and
[PR #268](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/268)
uses the spectral shift for supports of order at most five. The contribution
here is the sharp missing-edge minimum for arbitrary support size, including
unbounded K. The interval [6,6] refers to the original minimum over all legal
weights. These results concern a mathematical model.
