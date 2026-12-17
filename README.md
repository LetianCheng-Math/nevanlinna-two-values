# Nevanlinna’s two-value problem near positive integers

**Research draft · Letian Cheng · 17 December 2026**

[Read the manuscript (18 pages)](output/pdf/nevanlinna.pdf) · [LaTeX source](nevanlinna.tex) · [Exact checks](exact_checks.py) · [Numerical tests](diagnostics.py)

For a meromorphic function of prescribed order, how small can the combined frequency of two distinct values be relative to its growth? A change of range sends the two values to zero and infinity. Define

$$
K(f)=\limsup_{r\to\infty}\frac{N(r,0,f)+N(r,\infty,f)}{T(r,f)},\qquad
k(\rho)=\inf_{\operatorname{ord} f=\rho} K(f).
$$

## Proposed results

For each fixed positive integer $q$, the draft argues that some $\eta_q>0$ gives, for all $0<d<\eta_q$,

$$
k(q-d)=\frac{\sin(\pi d)}{q},\qquad
k(q+d)=\frac{\sin(\pi d)}{q+\sin(\pi d)}.
$$

This is a local result. **The manuscript gives no numerical neighborhood size and leaves the intervening orders open.** The argument assumes no conjectures or regularity of the zero and pole counts. The draft awaits independent review.

For lower order $\lambda$ and upper order $\rho$ in the same neighborhood, the proposed minimum is $\max\{k(\lambda),k(\rho)\}$, with $k(q)=0$. The draft constructs an attaining entire function even when $\lambda<q<\rho$. It also derives the corresponding maximum deficiency sum for entire functions.

| Sections | Argument |
| --- | --- |
| 1–4 | Select a large radius by penalizing angular dispersion in the integrated divisor count. |
| 5–8 | Isolate the dominant harmonic and prove a convexity comparison for the radial distribution. |
| 9–11 | Control shifts of sign changes and show a strict loss for mass split between discrete rays. |
| 12–13 | Truncate on disks of small characteristic to handle exponents between the lower and upper orders. |
| 14–16 | Alternate two rays of zeros, correct the rounding error in degree $q$, and deduce the deficiency bound. |

## Historical scope

- [Nevanlinna (1925), p. 49, formula (31)](https://doi.org/10.1007/BF02543858) gives the comparison values. [Hayman and Lingham, Problems 1.7 and 1.8](https://arxiv.org/pdf/1809.07200#page=9) record the two related problems.
- The range below one was known. [Hellerstein and Williamson (1969)](https://doi.org/10.1007/BF02786792) treated entire functions with zeros on a ray. Section 6 of their paper already supplies examples with distinct lower and upper orders in a single interval between consecutive integers.
- [Miles (2009), pp. 69–71](https://www.acadsci.fi/mathematica/Vol34/vol34pp69-108.pdf) proved the sharp bound just above one under the additional assumption that the combined count is asymptotic to a positive constant times a power of the radius. He also explains why a pointwise comparison with a single ray can fail.

## Revision note

The initial draft overstated the first convolution bound in Section 6. After removing the exponential, the first half of the convolution tends to $L+4$ on the positive tail while the original envelope tends to zero. The corrected bound is $b*W\ll L(qa+v)$. It gives the same integrated estimate against the angular defect used in Sections 6 and 8. The numerical tests include this tail as a regression case.

## Reproduce the checks

Run from the repository root with Python 3. The first script uses only the standard library. For the second, install NumPy and SciPy.

```sh
python exact_checks.py
python -m pip install numpy scipy
python diagnostics.py
```

The first script checks polynomial identities at the nodes for $1\le q\le256$ and five rational examples of a rounding estimate. The second tests 288 finite mixtures for $1\le q\le9$ with a fixed seed. Neither establishes the analytic bounds or provides formal verification.

To rebuild with a standard TeX distribution including Latin Modern, run

```sh
python -m pip install reportlab pypdf
pdflatex -halt-on-error nevanlinna.tex
pdflatex -halt-on-error nevanlinna.tex
python build_pdf.py
```

The final PDF is written to `output/pdf/nevanlinna.pdf`.
