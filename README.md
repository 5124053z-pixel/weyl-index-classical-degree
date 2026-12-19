# Index and classical degree for endomorphisms of the second Weyl algebra

Paper and verification scripts.

Archived on Zenodo: [doi:10.5281/zenodo.25416465](https://doi.org/10.5281/zenodo.25416465) (all versions).

For an injective endomorphism `φ` of the second Weyl algebra `A_2` over a field of characteristic
zero, the division ring of fractions of `A_2` is a left and a right vector space over that of
`φ(A_2)`; the two dimensions are the left and the right index of `φ`. The paper determines the
index for two families of non-surjective endomorphisms of `A_2`.

- **Theorem 1.1 (Airy type).** For the endomorphisms built from pairs of differential operators
  with commutator one attached to a polynomial `g` of degree `d` (A. Maeda,
  doi:10.5281/zenodo.25404464; this family contains the first counterexample, due to D. Kiselev,
  doi:10.5281/zenodo.24897505, with `d = 2`), both indices are equal to `2d`.
- **Theorem 1.2 (Legendrian type).** For the endomorphisms built from a rational Legendrian curve
  `γ`, a polynomial `m` with `deg m ≤ deg γ` and an integer `n` (A. Maeda,
  doi:10.5281/zenodo.25408765, after the example of S. Petkov, Hexagon 2612.01605), both indices
  are equal to `n·deg γ`, which is `n(n+2)` under the conditions of the existence theorem.
- **Theorem 1.3.** In both cases the index is the degree of the classical map, the polynomial
  symplectic map of `A^4` that the endomorphism quantizes.
- **Corollary 1.4.** Endomorphisms of the first family for different `d` are not related by
  composition with automorphisms of `A_2`.

The upper bounds rest on the observation that the equations inverting the classical map hold for
the operators as exact identities, without correction terms. For `d = 2` this is Kiselev's
argument for his index `4`.

## Status

- The proofs are written proofs. Nothing is formalized. Each of the two main arguments was read
  once by an independent AI reader, and the manuscript as a whole once more; their corrections are
  incorporated. No human expert has read it.
- The results depend on the two papers cited above, whose proofs are also written proofs.
- We do not prove that Petkov's operators coincide with those of the Legendrian construction for
  some curve; the value `24` is proved for the Legendrian endomorphisms with `n = 4`,
  `deg γ = 6`, not for Petkov's endomorphism as it stands.
- We do not determine intermediate division rings, and say nothing about endomorphisms with the
  same index.
- No computation was made in `A_2` itself; the scripts check the identities on which the upper
  bounds rest.

The proofs and the computations were developed with the assistance of Claude (Anthropic).

## Contents

| Path | Content |
|---|---|
| `paper/index.pdf`, `paper/index.tex` | the paper (9 pages) |
| `scripts/check_identities.py` | exact check of `[P,Q] = ħ` and the identities (2), (3) of Proposition 2.1 for nine polynomials `g` with `d = 1..4` |
| `scripts/check_petkov_identities.py` | checks the identities of Proposition 4.1, in both orderings, on a curve |
| `scripts/solve_h.py` | curve models (from the Legendrian paper) |
| `scripts/run_all.sh` | runs all checks (Python 3 with `sympy`; a few minutes) |
| `run_all.log` | output of `run_all.sh` |

## Licence

The paper (`paper/`) is licensed under CC BY 4.0 (`LICENSE-PAPER`); the scripts under the MIT
licence (`LICENSE`).
