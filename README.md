# Sixteen points in a disk under approximate quarter-turn symmetry

**Author — Ivaj**

A computer-assisted result for a restricted finite case of [Erdős problem 507](https://erdosproblemaday.com/problem/507). Independent review is welcome.

Let P consist of 16 distinct points of the closed disk of radius one centered at the origin. Write R(x,y) = (−y,x). Suppose

    max over p in P of min over q in P of ‖Rp − q‖₂ ≤ 1/5000.

Then the minimum unsigned area over all 560 triangles is at most the unique positive root A of

    976 A^5 + 3776 A^4 + 476 A^3 + 452 A^2 + 103 A − 9 = 0.

Equality holds precisely for the Cantrell configuration up to orthogonal transformations and relabeling. The value is approximately 0.06613476431095256567. The tolerance is an absolute Euclidean distance in units of the disk radius. No pairing, reflection symmetry, prescribed angles or boundary contacts are assumed. Any better 16-point example must violate this proximity test.

[Read the proof](PROOF.md) for the exact coordinates, coverage of the entire class and the stability estimate. The unrestricted optimum and the asymptotic exponent remain open here. The [known configuration and area polynomial](https://math.tejstead.com/heilbronn/circle/16/) are credited to the existing literature. That table divides areas by π. This repository uses ordinary areas.

## Reproduce

On Linux, use Python 3.10 or newer with the standard library and g++ supporting C++17 and 128-bit integer arithmetic. From the repository root run

    sha256sum -c SHA256SUMS
    bash verify.sh

The replay runs sequentially in a temporary directory without network access. The optional full command below uses Lean 4.0.0 core and a compiler with UBSan. Replace the path with the local Lean executable.

    bash verify.sh --lean /path/to/lean --negative --ubsan

The reference [log](replay.log) includes both Lean files and the rejection of four deliberately altered copies. Alternatively run each file using Lean 4.0.0, commit ec941735c80d.

    lean -j1 -M 500 -t 8000000 Disk16.lean
    lean -j1 -M 500 -t 8000000 Disk15.lean

## Evidence and scope

- check.py certifies the algebraic 16-point model, strict local maximum and dual data in dual.json. robust.py checks the rational constants used in the written averaging argument.
- cover.cpp and independent.cpp perform separate exhaustive covers of the normalized exactly symmetric class. They use different subdivisions and determinant bounds. Both were developed in this project. Neither represents external peer review.
- points16.json gives integer numerators with a common denominator. Use arbitrary-precision integers. The rounded configuration is a separate finite witness. Disk16.lean checks the disk constraints, cardinalities, minimum absolute determinant threshold, attainment and a decimal comparison. The determinant itself equals twice the area. Lean uses translated nonnegative coordinates and enumerates all triples by taking successive list tails. The kernel checks these finite computations without added axioms. The continuum proof combines mathematics with Python and C++.
- The supplementary 15-point files check a known layout. Disk15.lean checks 455 triples and compares the rational minimum to the earlier decimal witness. The roughly 5.25 × 10⁻⁴¹ difference reflects rounding of the same design. No record claim is made. check15.py and proof15.json give an auxiliary local certificate described in [the appendix](APPENDIX.md).
- The negative controls zero a dual row, duplicate a point, displace a target box and increase the 16-point integer threshold by one. The last control requires Lean.

## Sources and acknowledgment

[Problem statement and historical notes](https://erdosproblems.ai/wiki/problems/discrete_geometry/E0507) · [Asymptotic context and bibliography](https://teorth.github.io/optimizationproblems/constants/103a.html) · [Disk tables and attribution](https://math.tejstead.com/heilbronn/circle/) · [Pinned 16-point reference](https://github.com/tejstead/heilbronn-site/blob/a8c7bc6d4345389fb279a806dfd14f981188463d/data/canonical/circle/n16.json) · [Pinned 15-point reference](https://github.com/tejstead/heilbronn-site/blob/a8c7bc6d4345389fb279a806dfd14f981188463d/data/canonical/circle/n15.json) · [Hanyu Yang's disk census](https://severinvisionary.github.io/heilbronn-records/).

OpenAI Codex assisted with literature searches, mathematical arguments, construction of certificates, implementation, testing and writing. Ivaj is the sole author. The work makes no assertion of priority over unexamined results.

