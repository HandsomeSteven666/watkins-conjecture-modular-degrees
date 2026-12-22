# Proof index

This index follows the numbering in [the article](../Watkins.pdf). Bracketed numbers refer to its bibliography. The links to pages point into the distributed PDF.

## From a parametrization to a rank bound

1. [Theorem 1.1, p. 1](../Watkins.pdf#page=1) states the rank bound for every rational elliptic curve. Its two stronger inequalities assume that the rational two-torsion is trivial. [Section 15, pp. 66–67](../Watkins.pdf#page=66) proves the reduction to the optimal quotient and treats arbitrary targets.
2. For nonzero rational two-torsion, the rank bound is [Tang, Theorem 1.1, version 1](https://hexagonmath.org/2611.00285v1) [37]. Tang's Lemma 1.2 and Propositions 6.4, 7.6 and 8.2 give the reductions and the cases used in Section 15. The Selmer inequalities in the other branch do not follow from this citation.
3. In the absence of rational two-torsion, the three nonzero vectors form a single orbit. The residual image is either the symmetric group or its cyclic subgroup of order three. Equation (2) gives at least one odd bad prime. This is the step needed to recover the original rank bound from the additive estimate.
4. [Theorem 14.11, p. 66](../Watkins.pdf#page=66) collects the local estimates. [Corollary 15.1, p. 67](../Watkins.pdf#page=67) substitutes the improved odd-prime contribution of Proposition 12.9 in the same argument. Sections 16 and 17 give separate results and computations.

## The two sides of the comparison

| Passage | Hypotheses and conclusion |
| --- | --- |
| [Lemma 2.1, p. 5](../Watkins.pdf#page=5) | At the raised level the exponent of two is at most one. When it is one, the chosen maximal ideal contains U₂ − 1. These conditions enter Agashe–Ribet–Stein [1], Lemmas 5.11 and 5.20. The Gram determinant gives the denominator of the operator. |
| [Sections 3 and 4, pp. 6–10](../Watkins.pdf#page=6) | For the symmetric group image the integral dual uses the symmetric square of coinvariants. Lemma 3.1 accounts for the possible kernel of squaring on cohomology. Equation (5) counts changes of frame and movements of the ordinary line separately. Lemmas 3.2 and 4.1 give the local terms. |
| [Section 5, pp. 10–12](../Watkins.pdf#page=10) | With ramified ordinary residual action at two and an odd place left unrestricted, Allen [2], Theorem 3.2 and Corollary 3.3, give a finite flat complete intersection. The proof uses the ordinary modular lift of the curve. The calculation of the local finite condition precedes the use of Newton–Thorne [29], Theorem 5.4. |
| [Section 6, pp. 12–17](../Watkins.pdf#page=12) | For good supersingular reduction the connected finite flat problem at two uses Conrad [11]. The ordinary problem keeps the line as part of the parameter space. Lemma 6.3 allows a positive-dimensional special fiber. Section 6.4 compares modular degrees and uses the Kummer images of the original curve at its semistable twist. |
| [Sections 8 and 9, pp. 22–27](../Watkins.pdf#page=22) | For cyclic image, a transverse line fixes the relative scaling of the two residual eigenvectors. Lemma 8.3 supplies the integral residue estimate. Proposition 9.1 states the finite cohomological inequality for both images. |
| [Section 10, pp. 27–37](../Watkins.pdf#page=27) | At additive level the integral comparison uses differentials at the cusps and Česnavičius–Neururer–Saha [7]. Lemma 10.2 fixes the local representation. Proposition 10.8 puts the Jacobian weights inside the sum when the principal series varies. Proposition 10.9 treats tame potential good reduction. |
| [Section 11, pp. 37–43](../Watkins.pdf#page=37) | The cyclic additive case uses a real eigenline. Lemmas 11.4 and 11.5 give duality and support statements. Lemma 11.7 removes the weight loss for trivial local residual action. |

## Arithmetic hypotheses

The four inputs have two parts. A characteristic-zero point requires classical modularity. A family in characteristic two requires constancy of traces. The following table indicates where the two parts are proved in each setting.

| Setting | Input | Verification |
| --- | --- | --- |
| Symmetric group, ordinary or supersingular | [6.1](../Watkins.pdf#page=12) | [Proposition 7.3](../Watkins.pdf#page=21) |
| Cyclic group, ordinary | [8.1](../Watkins.pdf#page=22) | [Proposition 8.4](../Watkins.pdf#page=26) |
| Symmetric group, potentially crystalline | [10.5](../Watkins.pdf#page=31) | [Propositions 10.7 and 10.8](../Watkins.pdf#page=33) |
| Cyclic group, additive after excluding semistable twists | [11.2](../Watkins.pdf#page=38) | [Proposition 11.3](../Watkins.pdf#page=38) |

For coefficient points the relevant result is Theorem 1.1 of [Fontaine–Mazur modularity at the prime 2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf) [30]. Its use requires irreducibility, oddness, finite ramification and the de Rham condition with distinct weights. The fixed determinant and cyclotomic exponents determine the normalization. In the cyclic cases the irreducibility requirement applies to the characteristic-zero lift.

For curves, [Lemma 7.1](../Watkins.pdf#page=18) gives a propagation argument using [30], Proposition 6.1, the dimension estimates of Section 3, Theorem 5.1 and Lemmas 7.3–7.5. The auxiliary curves satisfy the hypotheses for propagation. The test curve is in the containing trace image. The proof draws on the method of Proposition 2.3 of [Unrestricted pro-modularity at the prime two](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Unrestricted-pro-modularity-at-the-prime-two-October-6-2026/two-adic-promodularity.pdf) [31]. The local step uses Theorem 3.2 and Lemmas 3.3, 3.5 and 3.6 of [31]. [Lemma 7.2](../Watkins.pdf#page=20) passes from locally algebraic vectors at absolutely irreducible de Rham points to support on the special fiber. [Section 14.1](../Watkins.pdf#page=54) treats unions of components, including the possibility of generically reducible local principal series points.

## Additive levels

* [Lemma 10.4, p. 30](../Watkins.pdf#page=30) proves the characteristic-zero adjoint vanishing used at additive levels. Newton–Thorne [29] applies in the non-CM case. The CM argument separates the quadratic character and applies [Kato, Theorem 14.2(1)](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=120) [19] to a weight-three theta series with twist parameter one.
* [Theorem 10.6, p. 31](../Watkins.pdf#page=31) uses Kisin [23] and [Tung](https://arxiv.org/abs/1908.06174) [40], Proposition 3.2.2, for the framed fixed-determinant potentially crystalline ring. The tangent argument tests regularity on the full generic locus. It identifies the dimension four as the sum of the dimensions of the coboundaries and the finite adjoint classes.
* [Section 12, pp. 43–50](../Watkins.pdf#page=43) combines the quadratic twist and auxiliary-prime estimates in equation (14). Lemma 12.7 treats the parity of the Manin constant for an optimal curve without rational two-torsion. Proposition 12.9 strengthens the odd-prime bound independently of the dyadic case.
* [Section 13, pp. 50–54](../Watkins.pdf#page=50) states the integral volume comparison in equation (15). Lemma 13.1 checks horizontal units and vertical ramification. Propositions 13.2 and 13.5 handle local image of order three and the unramified order-two case at exponent two, respectively.
* [Section 14, pp. 54–66](../Watkins.pdf#page=54) uses the cycle formula in [40], Conjecture 5.1.3 as proved in Corollary 8.0.2, with fixed determinant and trivial algebraic weight. Equation (17) uses the two modular characters of the finite group. Lemma 14.1 turns the cycle calculation into integrality of a divided differential. Lemma 14.4 treats the commutative component at exponent five. Lemma 14.6 and Proposition 14.7 supply the quotient argument at exponent three. The final conductor table compares the gains with the Kummer costs row by row.
