# Root location and expected jump counts under a stationary reversible CTMC

This is an implementation-audit derivation. Standard pruning, detailed balance, and block-exponential jump integrals are established methods. No global novelty claim is made for them or for the reduction below.

## Assumptions and notation

The observed tree is connected and undirected, its branch lengths are fixed and nonnegative, and its CTMC has generator Q and strictly positive stationary distribution pi. Detailed balance holds. Evidence at every node is represented by a fixed, nonnegative state-likelihood vector. Root placement changes edge orientation, not evidence or branch lengths. The root prior is pi at every candidate position.

For a particular edge with endpoints u,v and length t, let mu and nu be conditional evidence vectors from the u and v components after deleting that edge. Multiplicative constants in either vector cancel from conditional expectations. Write L = (pi elementwise-multiplied by mu)^T and

Z = L P(t) nu, where P(s) = exp(Qs).

Q_plus retains rates for ordered-state increases; Q_minus retains rates for decreases. Their diagonals are zero. J = Q_plus - Q_minus. These count events, not the magnitude of a stoichiometric change.

## Likelihood and jump integrals

Detailed balance gives diag(pi) P(t) = P(t)^T diag(pi). Reversing an edge therefore preserves the joint probability of endpoint states. Repeated edge reversals establish root invariance of the full observed-data likelihood and node-state posterior probabilities, under the stated stationary-root assumptions.

For a branch from parent to child, the unnormalized conditional expected jump-count matrix is

K_plus(t) = integral from 0 to t of P(s) Q_plus P(t-s) ds.

The upper-right block of exp(t * [[Q,Q_plus],[0,Q]]) is the same integral after a change of integration variable. The branch expectation is L K_plus(t) nu / Z. Reversing the branch exchanges the upward and downward expectations under detailed balance. This justifies the vertex reroot update that subtracts the old branch pair and adds its reversed pair.

For an interior root x units from u, the two edge pieces have lengths x and t-x. Their conditional contributions are computed as separate outward-oriented branches. All other edge orientations remain the same as for a root at u. Consequently, replacing the u-to-v branch by those two contributions gives the full-tree expectation. The expected total number of jumps is invariant to root location; gains and losses separately need not be.

## Derivative when moving the root along one edge

Moving the root an infinitesimal distance dx from u toward v reverses the orientation of precisely that infinitesimal segment. Its expected upward-minus-downward intensity, conditional on all data, is

D(x) = L P(x) J P(t-x) nu / Z.

If G(x) is the expected number of gains on the entire rooted tree, then

G'(x) = -D(x).

The loss derivative is +D(x). This also explains why expected endpoint changes and expected realized jump counts are different: a bridge can contain reversals even when its endpoints agree.

## Equal-rates reduction

Assume every off-diagonal rate equals r > 0, there are k states, and pi is uniform. Let a=kr, Pi=11^T/k, and R=I-Pi. Then

P(s) = Pi + exp(-a s) R.

Since J is antisymmetric, Pi J Pi=0. Define

A0 = L Pi J R nu,

B0 = L R J Pi nu,

C0 = L R J R nu.

Expansion gives

Z G'(x) = -[A0 exp(-a(t-x)) + B0 exp(-a x) + C0 exp(-a t)].

For y=exp(ax), stationary positions satisfy

A0 exp(-a t) y^2 + C0 exp(-a t) y + B0 = 0.

To avoid the uncentered coefficient scale, set z=exp(a(x-t/2)). The equivalent equation is

A0 z^2 + C0 exp(-a t/2) z + B0 = 0.

Every positive real root z giving x=t/2+log(z)/a strictly inside (0,t) is a stationary candidate. Evaluate G at those candidates and at both endpoints. For a nonzero quadratic there are at most two stationary candidates. A linear equation is handled separately. If the derivative is identically zero, the function is constant and an endpoint suffices. A zero-length edge introduces no distinct interior position.

On a finite tree, taking the minimum and maximum over each edge's endpoints and all its stationary candidates gives the continuum extrema under this ER model. This follows from continuity on the compact edge intervals and the elementary stationary-point condition. It is not a result for an arbitrary reversible Q: nonidentical eigenvalues produce a more general exponential sum.

## Exact off-grid example

For k=2, r=1, t=2, mu=(0.9,0.1), nu=(0.6,0.4), and pi=(0.5,0.5), the coefficients are A0=-0.05, B0=0.20, C0=0. The interior minimum is

x_star = 1 + log(4)/4 = 1.3465735902799727,

or fraction 0.6732867951399863 from the left endpoint. Expected gains there are 0.7942970121909536. The minimum over vertices and quarter/half/three-quarter positions is 0.7968581648969022. Therefore the declared finite grid misses the continuum minimum by 0.0025611527059486. All results use a stationary reversible model; the discrepancy is a discretization issue, not a likelihood-rooting difference.

An independent binary identity checks the signed count. For each realized two-state path, upward count minus downward count equals the terminal state minus the starting state. For this two-tip tree,

G(x)-Loss(x) = E[X_left+X_right | data] - 2 E[X_root(x) | data].

At x_star, this identity and the jump-integral implementation agree within 3e-15.

## Numerical requirements

1. Evaluate ER transition mass using `-expm1(-a*t)/k`; direct `1-exp(-a*t)` loses positive transition probabilities on tiny edges.
2. For a quadratic az^2+bz+c, scale coefficients before evaluating the discriminant. Use the cancellation-resistant pair q/a and c/q, with q=-0.5*(b+sign_plus(b)*sqrt(discriminant)), where sign_plus(b) is +1 for b>=0 and -1 otherwise. Treat degenerate and zero-q cases separately. The zero convention matters when the linear coefficient vanishes but the quadratic has nonzero real roots.
3. The centered form improves scale separation but is not sufficient by itself. When exp(-a*t/2) underflows, a linear/degenerate polynomial can lose a genuine near-endpoint stationary root. Use log-domain calculations or a high-precision fallback. In the binary example the root remains t/2+log(4)/4 at t=400 or 1000 even though exp(-a*t) is exactly zero in double precision.
4. Very small discriminants and coefficients require a documented tolerance tied to floating-point scale. Do not label every small coefficient exactly zero without checking the resulting function values or a higher-precision calculation.
5. Test zero-length edges, hard and soft observations, arbitrary strict order permutations, tied/flat extrema, large elapsed rates, and both boundary limits. A claimed complete list of candidates should preserve diagnostics for coefficient degeneracy and any fallback.
6. The derivative can become numerically flat over a long-edge interior. Stable extrema values may remain available while the location of an extremum becomes practically unidentifiable. Avoid biologically interpreting a highly precise root coordinate in that regime.

## Interpretation

These are extrema of posterior conditional expectations at fixed Q, tree, lengths, and evidence. They are not posterior credible intervals, confidence intervals, or an inferred distribution over historical roots. Reversibility with a stationary prior supplies no observed-data likelihood preference between candidate roots. An external outgroup, time/clock information, nonstationary process, or other genuinely directional evidence is needed to prefer one historical root.

Even a gain/loss imbalance that retains its sign across all roots is a conditional pattern in the observed data. It does not demonstrate unequal evolutionary gain/loss rate parameters or selection for increasing oligomerization. Ascertainment, state coding, label error, and family sampling remain separate inferential questions.
