# Review of scope and numerical checks

## Origin

On 26 December 2026 we checked Mamatsashvili and Chagelishvili, arXiv:0708.3753v1. Their equations (12), (14) and (15) give the normalization. In particular their radial drift rate is −2 A Ky, the shear parameter A is −3/4, and the potential variable is rescaled here by −Q/2. The powers of b/K in the squared frequency carry coefficients 27/4 and −6. Their Section 4.2 and Figs. 7 and 8 discuss numerical cavities. They do not give the centered exact zero count formulated here.

We also screened literature on vortex-driven density waves, shearing-sheet interference and self-gravitating disks. Bodo et al. and Mamatsashvili and Rice supply physical background, not the proposed near-threshold count. The catalogue screen used swing amplification, shearing sheet, Keplerian disk or disc, Toomre and vortex-to-wave terms. PC-15599 treats a static Love number in a different model. We did not locate a solution or a previous explicit statement of this centered counting problem. Search coverage is incomplete.

## Analytical review

- Even forcing removes the odd fundamental test on the full line. The odd moment still enters the half-line calculation about a displaced frequency minimum. A preliminary estimate of that moment was insufficient. Its exact Gaussian transform now gives the derivative term in (9).
- The forcing subtraction uses a cutoff so no boundary value at infinity is assumed. The central contribution combines an oscillatory primitive and the derivative of the homogeneous solution. Evaluating only the primitive would give no limit.
- The Weber comparison covers both δ≤h and δ≥h. Freezing matching coefficients is justified in the integrated observable with an absolute O(h^(1/4)) bound. A pointwise relative approximation would not justify the sign argument near the transition.
- The count lower bound uses first attainment of successive phase levels. It does not infer monotonicity from a bounded phase correction. Any uncounted pair of roots could increase the total.

## Finite checks

The companion scripts reproduce all five rigorous signs by ball propagation, then check them using backward forced evolution with two terminal conditions at different cutoffs. The independent calculations agree in sign and lie inside each enclosure. The symbolic and numerical script tests 16 damped Weber moments, including λ=0. A separate review used Prüfer coordinates at two further cutoffs, reproducing all signs, and checked the central constant by oscillatory quadrature and the comparison phase by parabolic cylinder functions.

The analytic passage to the threshold, as well as the estimate on the infinite tail in the finite checker, requires mathematical review. The checker does not prove the global limit.
