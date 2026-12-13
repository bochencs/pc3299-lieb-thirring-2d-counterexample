# Discovery and replay

The suggested exponent and lattice come from Frank, Gontier and Lewin,
arXiv:2010.02981. The search used reciprocal generators of length one.
Fixed-peak iteration alternated approximate first-band solves and updating
the well proportionally to the power `1/gamma` of the averaged density
weighted by the binding energy to power `gamma-1`. Peaks 2.5, 2.7 and
2.9 gave approximate improvements of 5.8, 6.5 and 5.3 ppm. The chosen
peak was 2.65, with a 48 by 48 spatial mesh and 10 by 10 momentum mesh.
Fourier modes through radius 12 were rounded in units of 10^-12.

Approximate normalized fiber vectors on a 14 by 14 Chebyshev mesh were
scaled by `(binding/0.67)^((gamma-1)/2)` before interpolation. The stored
vectors use radius 11, total degree at most 14 and units of 10^-10.
The search used floating point; none of those approximations is assumed
correct. Global polynomial integration replaces a fine wedge subdivision.

The first denominator trial failed the comparison; the sign of the
binomial loss recurrence was corrected. The radial starting bracket was
located by approximate shooting and checked independently with Taylor
intervals. Audit changed dyadic grid reduction from floor to ceiling to
preserve the upper bound. Reported digits did not change. The final
standard-library replay passed; `-O` and `-OO` were rejected.
No search script, optimizer convergence, or unpublished data is required
for replay.
