# A new theory of fixed point subfactors

These computations illustrate the formulas and examples in the paper. All inputs are generated locally. The proofs in the paper are independent of the programs.

## Running the checks

Use Python 3 and NumPy. We tested with Python 3.12.16 and NumPy 2.3.5. From this folder, run

```sh
python3 additional_checks.py > additional-run.txt
diff -u additional-output.txt additional-run.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 checks.py > checks-run.txt
diff -u checks-output.txt checks-run.txt
```

Each comparison should produce no output. Run Python with assertions enabled. The first script is quick. The second uses dense matrix decompositions, can require several GB of memory and took about 5 minutes on one core. Neither script needs a network connection or modifies the reference outputs.

## Checks from Claude's referee report

`checks.py` and `checks-output.txt` are the original program and output supplied with Claude's report. The opening comment of the program gives the title of the draft under review. The random tests use fixed seeds.

| Result | Computation |
| --- | --- |
| Proposition 4.5 | Compares stabilizer and intertwiner dimensions for 3 through 7 points. |
| Proposition 7.6 | Computes the free product dimensions by Boolean cumulants and tests the first excess formula on 40 inputs. |
| Proposition 9.1 and Theorem 9.4 | Compares ballot coefficients with the fusion rules and counts walks for the 3 graphs of norm 2. |
| Lemma 8.3 | Computes contraction kernels and samples words to test their span. |
| Lemma 8.4 | Computes the ranks of the raising maps R and S. |

The dash at l = 3, m = 8 means that the program checks the dimension and contractions but skips the dense word rank computation. The false strictness at s = 3 and the zero ranks of R at l = 2 are the expected boundary cases. Numerical rank tests use floating point arithmetic.

## Additional checks

`additional_checks.py` produces `additional-output.txt`.

- Section 3 checks the edge weights and the normalization of the Jones projections for the 3 graphs in the paper.
- Theorem 7.3 is tested for the compact dual of the group S3 × Z2. A scalar cocycle and a matrix cochain give a matrix-valued twist on M2. One can tensor with the identity action on a finite factor. The script checks the cocycle and covariance identities, product, fixed part and trace using integer matrices. Reversing the order of the twist and regular unitary fails the product test.
- Lemma 8.4 is checked independently by applying the Jones–Wenzl recursion directly to the tensors defining R. The test uses floating point eigenvalues of the Gram matrix.
- Theorem 9.5 is tested by separately inverting the ballot and annular systems for regular group inclusions and matrix amplifications, including nonzero weight 1. The forked graph gives the impossible multiplicity −1 in degree 3.
- Section 12 checks the cocycle identity and the alternating determinant on integer exponents before exponentiating. The checks run through 10,000 quadruples and 1,000 triples.
