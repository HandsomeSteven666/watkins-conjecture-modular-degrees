# Watkins's conjecture on modular degrees and finite adjoint Selmer groups

Xiuzhi Yang

## Reading the paper

[Watkins.pdf](Watkins.pdf) is the article. Theorem 1.1 gives the rank and Selmer bounds. The guide on page 4 separates the cases by residual image and reduction at two. Theorem 14.11 contains the conductor table. Section 15 assembles the proof and gives a refinement using local two-torsion. [The proof index](support/Proof-index.md) identifies the external results used at each stage.

[Watkins.tex](Watkins.tex) is self-contained, including the bibliography. With a current installation of TeX Live or MiKTeX, run the following commands in this directory.

    pdflatex -halt-on-error Watkins.tex
    pdflatex -halt-on-error Watkins.tex
    pdflatex -halt-on-error Watkins.tex

The source uses the AMS article class, Latin Modern, mathtools, microtype, geometry, xcolor, hyperref, enumitem and booktabs. It requires no separate bibliography processor.

## Reproducing the calculations

Both default checks use only the Python 3.9 or later standard library and run offline. Run them from the directory containing this file.

    python support/check_identities.py
    python support/check_ranks.py

The first checks the symmetric-square boundary calculation, the polynomial identities for the auxiliary Gram matrix, the finite linear algebra in Lemmas 11.7 and 14.4, and the numerical comparisons in the twist and conductor arguments. It enumerates 10,080 triples of two characters and a subspace. Of these, 9,210 pass the scalar test and 128 enter the half-trace test.

The second checks the rank inequality on every curve row in the two conductor intervals. It uses the archived two-descents on curves with no rational point of order two. It also computes local two-torsion contributions, tests Corollary 15.1 and checks the geometric estimates of Section 16. Counts are by curve, including different curves in an isogeny class.

| Conductor | Curves | Odd torsion order | Selmer bound attained | Corollary 15.1 attained |
| --- | ---: | ---: | ---: | ---: |
| Below 10,000 | 64,687 | 29,859 | 3,770 | 4,416 |
| 10,000 through 19,999 | 67,848 | 33,842 | 2,656 | 3,291 |
| Total | 132,535 | 63,701 | 6,426 | 7,707 |

The numerical calculations are independent of the proof. Section 17 explains the tests and gives examples.

## Recomputing two-descents

The files named `support/descent-*.csv` contain one row per curve of odd torsion order, in the order of the original data. Each row gives the curve label and the first three entries returned by [PARI/GP ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank). The columns are `label`, `lower`, `upper` and `cassels`. On this subset the two-Selmer dimension equals `upper + cassels`. The recorded rank must lie between the two rank bounds.

To calculate the descents from the five Weierstrass coefficients, supply the path to the GP executable. The tables were computed with PARI/GP 2.19.1.

    python support/check_ranks.py --gp /path/to/gp

The program compares the Selmer dimensions by label. To save fresh tables, append `--write fresh`. The output files must not already exist. To restrict either form of the check to one interval, append `--range 00000-09999` or `--range 10000-19999`.

## Data and integrity

The two files in [support/ecdata](support/ecdata) whose names begin with `curvedata.` are unmodified extracts from [John Cremona's Elliptic Curve Data](https://github.com/JohnCremona/ecdata/tree/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/curvedata) at commit `6fedd3ab463a70e52061ebc0b04832ad19fd2e01`. The [original description](support/ecdata/README.md) and [Artistic License 2.0](support/ecdata/LICENSE) accompany them. The program checks both file digests and the digests of the ordered label and Selmer dimension pairs.

[SHA256SUMS](SHA256SUMS) records the SHA-256 digest of each distributed file other than the manifest itself. Where GNU coreutils is installed, run `sha256sum -c SHA256SUMS` before rebuilding the article.
