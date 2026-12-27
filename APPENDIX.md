# Auxiliary 15-point check

This is a precision check for the [Cantrell layout](https://math.tejstead.com/heilbronn/circle/15/). The comparison with the [40-place reference](https://github.com/tejstead/heilbronn-site/blob/a8c7bc6d4345389fb279a806dfd14f981188463d/data/canonical/circle/n15.json) concerns rounding only.

The pairs (0,6), (1,4), (13,2), (7,3), (5,12), (8,11), (14,9) have coordinates (x,y) and (x,−y). Point 10 is (c,0). The 16 unknowns are the seven independent pairs, c and the minimum doubled area. The system f in check15.py sets one oriented determinant per active reflection orbit equal to the last variable and three squared radii equal to one.

The center u in proof15.json is scaled by 10^80 and the approximate inverse V by 10^12. Set r = 10^−72. Exact central differences give the Jacobian J because f is quadratic. In the induced infinity norm the checker verifies

    ‖V‖ < 1000,     ‖V f(u)‖ < r/2,     ‖I − V J(u)‖ < 1/4.

On the closed r-ball the Jacobian changes by at most 12r in row-sum norm from the six determinant partials, including the effect of reflection. Thus x ↦ x − V f(x) maps this ball into itself with Lipschitz constant below 1/2. The last matrix inequality ensures V is invertible, so the unique fixed point is a root. The checker verifies signs and inactive margins exceeding 19r for determinants and 6r for disk constraints. Reflection supplies the paired contacts. There are 25 active triangles and six boundary points.

The 58 dual witnesses for all 29 coordinates remaining after fixing y₁₀ = 0 satisfy the same inequalities as in Section 2 of PROOF.md. That local argument applies without reflection restrictions. No global optimality follows for 15 points.

The rational test in Disk15.lean uses denominator 10^64. It compares against the earlier minimum taken from the pinned file, with the disk table's division by π removed.

