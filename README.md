# Unconditional Arithmetic Quantum Unique Ergodicity for Spherical Cusp Forms on Split Spin_7 and Spin_8

Qian Peng and Peiwei Wu · January 1, 2027  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

For the simply connected split groups of types $B_3$ and $D_4$, the paper proves that the position probabilities of normalized full-level spherical joint cuspidal eigenfunctions converge to invariant probability as the Laplace eigenvalue tends to infinity. The ordered-frame limit has total mass and Haar mass $c=\lambda=1$. The result covers singular spectral directions and requires no local bounds on the Satake parameters or exclusions of cuspidal packets.

## Guide to the argument

The manuscript is self-contained in [main.tex](main.tex). Sections 2–4 set up the Spin Hecke action and a criterion for controlling a parabolic shift. Sections 5–7 prove the required estimates for the line, the two-plane and the remaining nodes. Section 8 gives a separate argument for reductive stabilizers by comparing moments after restriction of the kernels.

Sections 9–12 follow the limiting measure from ordered frames to conditional measures on expanding leaves. Even Hecke rows detect approximate returns, and a count of rational subspaces near a kernel rules out trivial connected leaf symmetry. The proof concludes with unipotent measure classification and a rationality argument.

Section 13 gives a conditional result for split $B_n$ and $D_n$. It specifies a bound on coefficients of orbit polynomials at sufficiently many primes, with an additional spectral restriction in type $D_n$ for $n\ge5$. The examples there concern local operators and counting estimates. They give no counterexample to equidistribution.

## Reproducing the finite calculations

Run the following command from this directory with Python 3.9 or later. The program uses only the standard library and reads no external data.

```sh
python3 -I -B -W error ./verify.py
```

The program raises an exception on a failed comparison. A successful run ends with `PASS — finite algebra and counts only`.

| Calculation | Scope |
| --- | --- |
| Roots, parity and triality | Simple coroots through rank 13, the small column orbits, and a finite grid for the diagram involution |
| Local equations | Exact Laurent multiplicities for the two half-spin products, the Sylvester determinant at zero, and finite scalar substitutions in the eliminations |
| Incidence and extensions | Polar spaces of dimensions five and six at the indicated small primes, twisted translations, and maximal singular spaces in a split six-space over the field of three elements |
| Growth and return counts | Primitive second columns in four ranks, neutral exponents, two-length inequalities through rank 16, and pairs of nilpotent matrices at 3 and 5 |
| Weights and cutoffs | Finite tests of the outer gap, sign symmetry, shifted weights, preimage bounds and a decaying shift mode |

The operator estimates, the passage to conditional measures, and the convergence theorem are proved in the text. Finite enumeration only tests the indicated cases.

## Citation and license

[CITATION.cff](CITATION.cff) gives the citation metadata. The manuscript and accompanying program are distributed under the [Creative Commons Attribution 4.0 International license](LICENSE).
