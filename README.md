# A new theory of fixed point subfactors

**Astra 6.3 and Banica 2.1** (December 2026)

This repository contains the 50-page preprint, its LaTeX source, two Python scripts and their reference outputs.

## Summary

For a minimal action of a compact Kac quantum group $G$ on a factor $P$, the finite dimensional inclusion and its $G$-action determine the standard invariant of the fixed point subfactor. What information about the action on $P$ do we need when we drop minimality?

We retain semiduality, meaning that every finite dimensional unitary representation has a unitary eigenmatrix. The additional data are the relative commutant $C=(P^G)'\cap P$ and the actions of $G$ and its dual on $C$.

- **Planar algebras.** We compute both rows of higher relative commutants and the planar operations. When $D_0\subset Z(D_1)$, we give formulas on loops of the bipartite graph and recover the positive boxes by averaging at a single vertex.
- **Reconstruction.** For a faithful, centrally ergodic action on a finite dimensional algebra $D$ preserving its canonical trace, we characterize the subfactors obtained from $\mathbb C\subset D$. A planar embedding into the graph of this inclusion extending the prescribed scalar boxes exists exactly when the action on $P$ is induced from a minimal action of a quantum subgroup.
- **Integer index.** Every subfactor of index $N=\dim D\geq 4$ has a unique tracial semidual realization over the given inclusion for the quantum automorphism group of $D$. At square index $N=l^2$, taking $D=M_l(\mathbb C)$ gives the projective quantum group $PO_l^+=PU_l^+$.
- **Examples.** At every composite index greater than 4 we construct irreducible infinite depth subfactors of the hyperfinite factor with a continuum of principal graph norms. At index 16 we also obtain a continuum of pairwise nonisomorphic planar algebras with the same box dimensions.

## Contents

[056.pdf](056.pdf) is the paper and [056.tex](056.tex) is its LaTeX source.

| Program | Reference output | Computational checks |
| --- | --- | --- |
| [checks.py](checks.py) | [checks-output.txt](checks-output.txt) | Stabilizer dimensions, free products, contraction kernels, raising maps, ballot numbers and graphs of norm 2. |
| [additional_checks.py](additional_checks.py) | [additional-output.txt](additional-output.txt) | Graph weights, twisted crossed products, the Jones–Wenzl recursion, annular multiplicities and the diagonal obstruction. |

## Computational checks

Run the following commands from the repository root with Python 3 and NumPy installed. Both scripts generate their inputs locally.

```sh
python3 additional_checks.py > additional-run.txt
diff -u additional-output.txt additional-run.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 checks.py > checks-run.txt
diff -u checks-output.txt checks-run.txt
```

Each comparison should produce no output. We tested with Python 3.12.16 and NumPy 2.3.5. The first script runs in a few seconds. The second uses dense matrix decompositions, can require several GB of memory and took about 5 minutes on one core.

<details>
<summary>Details of the checks</summary>

Claude supplied `checks.py` and `checks-output.txt` with the referee report. The opening comment of the program gives the title of the draft under review. The random tests use fixed seeds.

- **Section 3.** We check the normalization of the Jones projections for the graphs of $\mathbb C^3$, $M_3(\mathbb C)$ and $\mathbb C\oplus M_2(\mathbb C)$.
- **Section 4.** The two dimensions in Proposition 4.5 are both 14 for 3 points. They are 15 and 14 for 4 through 7 points.
- **Section 7.** For Theorem 7.3 we test a matrix-valued twist on $S_3\times\mathbb Z_2$. Reversing the two factors in the implementing unitary makes the product identity fail. For Proposition 7.6 we compute free product dimensions using Boolean cumulants and check the first excess formula on 40 inputs.
- **Section 8.** We compute the contraction kernels and test the span of the words numerically. At $l=3$, $m=8$ the dash indicates that the dense word rank computation is skipped. We check the raising map $R$ independently by Jones–Wenzl recursion. Its vanishing at $l=2$ is expected.
- **Section 9.** We compare the ballot coefficients with the fusion rules, count walks on the three graphs of norm 2 and invert the ballot and annular systems independently through degree 20. The rooted forked graph gives $h_3=-1$.
- **Section 12.** We check the cocycle identity on 10,000 quadruples and the alternating determinant on 1,000 triples, using integer exponents.

The rank tests use floating point arithmetic. The proofs in the paper are independent of these computations.

</details>
