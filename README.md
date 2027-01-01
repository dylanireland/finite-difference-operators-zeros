# Zeros of finite differences with imaginary step

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.11725](https://hexagonmath.org/2612.11725).

O. Katkova, M. Tyaglov and A. Vishnyakova closed a paper on finite differences with four conjectures [1]. The note in
this repository, [paper.tex](paper.tex), decides them, as far as they are precise.

## The question

Take a polynomial p and compare its values at two points of the complex plane, one a step h above z and one a step h
below z. The simplest such difference is

    D p(z) = (p(z + ih) - p(z - ih)) / (2i)

and the general one has an angle T in it: (e^(iT) p(z + ih) - e^(-iT) p(z - ih)) / (2i). The result is again a
polynomial. Where are its zeros, if one knows where the zeros of p are? If p has only real zeros, then so has D p, and
none of them is a multiple zero. This is known. The four conjectures are about other polynomials.

## The answers

| Conjecture | Answer |
| --- | --- |
| If all zeros of p are in the left half of the plane, then D p has no zeros in the right half except real ones. | False for every T and every h. |
| For p = 1 + x + ... + x^n the zeros of D p are real and alternate with their mirror images, up to a factor x. | For T = 0 true for all n exactly if h is at least 1 or at most -1. For every other T false if h is small. |
| For almost all p the zeros of D p are simple, and the exceptions are the polynomials of a certain form. | The first half is true, the list of exceptions is not complete. |
| D makes the horizontal strip smaller in which the zeros lie. | True for the smallest strip around the zeros of p, unless they are all on one line. False if one strip has to do for all p. |

An example for the first line, which one can check by hand, is p(z) = 10z^4 + 10z^3 + 20z^2 + 19z + 1 with T = 0 and
h = 1. All its zeros have a negative real part, and D p(z) = 40z^3 + 30z^2 + 9 has two zeros near 0.12 + 0.46i and
0.12 - 0.46i.

It is known from [1] that the zeros of D p are simple if those of p lie in a horizontal strip whose width is at most h.
The note shows that for T = 0 no larger width is enough. The authors had supposed that 2h is enough.

## Check it

    python3 verify.py
    python3 second_check.py

Both need Python 3.8 or later and no other packages, and take a second or two. The last line has to be CONFIRMED. The
first program computes with fractions. It checks the examples and the second line of the table for n up to 16. The
second one shares no code with it, computes zeros numerically and tests the statements on random polynomials.
The proofs do not use them.

## Earlier work

That D p has only real zeros if p has only real zeros goes back to G. Pólya and N. G. de Bruijn [2]. De Bruijn also
found how much the strip shrinks for polynomials with real coefficients. The paper of Katkova, Tyaglov and Vishnyakova
[1] has much more on operators of this kind. Its conjectures are quoted here from the preprint of 2019. The printed
version was not available to me.

For one function with zeros that are symmetric about a line, the xi-function of Riemann, J. C. Lagarias [3] proved in 2005
that all zeros of the difference are on this line and simple if the strip has a width of at most 2h. L. de Branges knew
this before. The statement above on strips of width h, which is from [1], does not assume that the zeros are symmetric.

How the work was made is stated in the Acknowledgments of the paper.

## References

1. O. Katkova, M. Tyaglov and A. Vishnyakova, [Hermite-Poulain theorems for linear finite difference
   operators](https://doi.org/10.1007/s00365-020-09507-0), *Constructive Approximation* 52 (2020), 357-393.
   [arXiv:1901.06398](https://arxiv.org/abs/1901.06398v1).
2. N. G. de Bruijn, [The roots of trigonometric integrals](https://doi.org/10.1215/S0012-7094-50-01720-0), *Duke
   Mathematical Journal* 17 (1950), 197-226.
3. J. C. Lagarias, [Zero spacing distributions for differenced L-functions](https://arxiv.org/abs/math/0601653), *Acta
   Arithmetica* 120 (2005), 159-184, Theorem 2.1.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
