# A restricted optimum for the Heilbronn problem in the disk

**Ivaj**

Let T(a,b,c) = det(b−a,c−a), and let d(P) be the minimum of |T| over triples of distinct points. The area objective is d(P)/2. A collinear triple counts as zero. Throughout R is the counterclockwise quarter-turn about the origin. We prove the theorem in [README.md](README.md).

## 1. The equality example

We use the 16-point arrangement attributed to David Cantrell in [the disk table](https://math.tejstead.com/heilbronn/circle/16/). Here is an algebraic realization. Take z in (0.249, 0.250) solving

    F(z) = z^5 + 2z^4 − 16z^3 + 24z^2 + 3z − 2 = 0.

The polynomial changes sign and its derivative is positive throughout this interval. Set

    W = 1 + z²                  S = 3 + 2z − z²
    B = 1 + 2z − z²             C = 1 + 3z − 7z² + 3z³
    p₀ = (1,0)                  p₄ = C(1,z)/(SW)
    p₈ = B(1−z,1+z)/(2W)        p₁₂ = (1−z²,2z)/W.

For each listed index i take p(i+j) = R^j p(i) for j = 1,2,3. Denote the resulting set by P*. Its minimum absolute determinant is

    d* = z(1−z)²/W > 0.132269528.

The script check.py clears the common denominator 2SW, reduces equalities modulo F and bounds signs on a rational bisection interval [l,u]. For a polynomial with coefficients aᵢ in ascending order, evaluation at l incurs error at most (u−l) Σ i |aᵢ| since the interval lies inside [0,1]. The script certifies all 560 triples, 28 attaining d*, and eight boundary points. It also verifies that A = d*/2 solves the polynomial in the README. Its coefficients above degree zero are positive, so there is only one positive root.

## 2. A local estimate allowing unrestricted displacements

Use the rotation gauge y₀ = 0 with x₀ positive. Let v be the remaining 31 coordinate displacements from the displayed example, and ρ their maximum absolute value. Apart from this choice of frame, do not impose symmetry. We claim for every feasible displacement with ρ ≤ 1/2048 that

    d(P) ≤ d* − ρ/400 + 4ρ² ≤ d* − ρ/2000.                  (1)

Let G contain the gradients at P* of each active signed determinant (choose the sign giving d*) and each active disk slack 1−|p|². Drop the y₀ column. The rows follow the lexicographic order of the active triples followed by increasing boundary indices. For each coordinate j and both signs, dual.json provides nonnegative weights w, scaled by 10^10. The exact checks in check.py give

    Σ wᵢ < 391,         ‖wᵀG − (±eⱼ)ᵀ‖₁ < 1/1000.

Specifically, each model coordinate has error below 2/10^14 in the auxiliary grid approximation. Each gradient entry then has error below 4/10^14 and each row has at most six nonzero entries. The checker adds the resulting upper bound to the computed residual. The rows of weights alternate positive and negative target signs.

If ρ > 0 choose ±vⱼ = −ρ. Then wᵀGv ≤ −0.999ρ. Some row applied to v is below −ρ/400 because 391/400 < 0.999. Such a row cannot be a disk slack, whose quadratic remainder is nonpositive and whose initial value is zero. For a triangle the remainder is the determinant of its three displacement points, of magnitude at most 4ρ². Indeed it is affine separately in each point, so its absolute maximum in the square [−ρ,ρ]² occurs at corners. Each signed determinant has gradient one-norm at most 8 since the three cyclic differences of each coordinate have absolute sum twice its range. As 8ρ + 4ρ² < 0.13, the active signs are unchanged. The selected row proves (1). The zero displacement case is immediate.

## 3. Exhausting the exactly invariant sets

Suppose RQ = Q and |Q| = 16. All orbits except the origin have length four, so the origin is absent. Divide by the largest radius b, which is positive and at most one. Rotate to put a largest-radius point at (1,0). Choose one representative of each remaining orbit in the closed first quadrant. Reflection across the diagonal preserves the anchor orbit and allows Σx ≥ Σy for the other three representatives. Sort these by x. Ties and axis points remain covered. The six coordinates lie in [0,1]^6.

**Cover lemma.** If the normalized set has minimum absolute determinant at least 0.13226940, the six normalized coordinates lie within maximum distance 0.000200 of

    (0.372424, 0.092836, 0.507632, 0.844747, 0.882994, 0.469385).

Here are the exhaustive checks establishing this lemma. Both start with the entire closed cube. Bisections include their common boundary. Boxes inconsistent with the disk, order or sum inequalities may be discarded. For a quadratic determinant f on a box of center c and half-widths r, write its degree-two part as a sum of terms aᵢⱼ xᵢxⱼ. The triangle inequality gives

    |f(x)| ≤ |f(c)| + Σ |∂ᵢ f(c)| rᵢ + Σ |aᵢⱼ| rᵢ rⱼ.

One upper bound strictly below the cutoff excludes a box. Testing even a subset of triples is sound for exclusion. Boxes lying wholly inside the stated neighborhood are accepted. Every remaining box is split, with any unresolved limit producing failure.

- cover.cpp halves all six coordinates, testing prefixes when possible. For X,Y = R^j X and Z, the coefficient for the shared displacement of X is, up to a quarter-turn, Y−Z + R^(−j)(Z−X). The remainder bound follows from |det(u,v)| ≤ 2 ‖u‖∞ ‖v‖∞ for each cyclic product. The search visits 63,403 nodes and accepts 461 local boxes.
- independent.cpp bisects one coordinate at a time in the repeating order x₁,x₂,x₃,y₁,y₂,y₃. It expands the six products of each tested determinant and differentiates the monomials directly. It visits 1,107,193 binary nodes, reaches depth 113 and accepts 473 local boxes.

Both have zero unresolved boxes. Coordinates are scaled by H = 2^24. The cutoff is rounded downward after multiplication by H². Its numerator uses 128-bit arithmetic. Variable intermediates are bounded conservatively by 100H² + 10^7 H < 2^63. The different accepted counts reflect different subdivisions.

By check.py the displayed center is within 0.000001 of the exact representatives. Rotating by multiples of 90 degrees preserves the maximum norm. Thus the normalized displacement has ρ ≤ 0.000201. Equation (1) proves the sharp bound in this class. Equality requires b = 1 and ρ = 0. Sets below the cutoff already satisfy the strict bound.

## 4. Passing from approximate to exact symmetry

Suppose P meets the proximity assumption with ε = 1/5000. We need only consider d(P) ≥ d* − 5·10⁻⁹ since smaller values satisfy the strict conclusion. The following argument covers every such set. The scalar inequalities are checked in robust.py.

**Matching.** Pairwise distances are at least d(P)/2 because every altitude is at most two. This exceeds 4ε. Thus each Rp has a unique partner within ε. Two distinct rotated points cannot share a partner. The resulting permutation σ satisfies σ⁴ = id since the accumulated error is at most 4ε. If σ² fixes a point, that point lies within ε of the origin by the two-step bound. At most one such point exists by separation. Counting the 16 points modulo four now forces four cycles of length four.

**Averaging.** Form

    q(i) = (1/4) Σ_{k=0}^3 R^(−k) p(σ^k i).

Then q(σ i) = Rq(i). The four terms lie within distances 0, ε, 2ε, ε of p(i), using the inverse matching for the last one. Hence |q(i)−p(i)| ≤ ε. The q(i) are distinct by separation and lie in the disk by convexity. Moreover each of the four terms lies within ε of q(i), by equivariance and the same bound at σ^k i.

For a fixed ordered triple of indices, compare its four rotated determinants with the determinant of the averaged points. Expanding T as the sum of three cyclic cross products shows that each difference is at most 6ε + 3ε² in magnitude. This is less than d(P), so the four determinants have the same sign, with absolute values at least d(P). On averaging, all terms linear in the displacements from the q(i) cancel. The three remaining quadratic terms cost at most 3ε². Thus

    d(Q) ≥ d(P) − 3ε² ≥ d* − δ,     δ = 1.25 · 10⁻⁷,
    d* − δ > 0.13226940.

**Returning to the local estimate.** Apply Section 3 to Q, writing b for its maximum radius. Use the same orthogonal transformation and labeling on P, leaving P unscaled. From (1) for the normalized Q,

    ρ ≤ δ / (1/400 − 4 · 0.000201) < 0.000074,
    1 − b ≤ δ/d* < 0.000001

where the second bound uses d(Q) ≤ b² d*. Now q₀ = (b,0) and |p₀−q₀| ≤ ε. Rotate P to make y₀ zero and x₀ positive. The absolute sine of the required angle is at most ε/(1−0.000201) and its cosine exceeds 0.9999. The chord displacement of any disk point is less than 0.000202 by the half-angle identity. The final maximum coordinate error from P* is less than

    0.000200 + 0.000001 + 0.000074 + 0.000202 < 1/2048.

Applying (1) to P itself proves the desired bound with equality only at the model in this frame. Conversely every orthogonal image of P* is exactly invariant under R, since reflection conjugates R to its inverse. This proves attainability and uniqueness in the stated class.

