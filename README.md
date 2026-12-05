# The Riemann hypothesis analogue for Ono’s extended zeta polynomials

We prove the Riemann hypothesis analogue that Katsuhiko Ono conjectured for extended zeta polynomials in coding theory.

**Theorem.** For every integer $m\ge0$ and every real $\alpha\ge2$, each zero of $P_\alpha^{(m)}(T)$ has modulus $1/\sqrt\alpha$. Writing $T=\alpha^{-s}$, this places every zero on the critical line $\operatorname{Re}(s)=1/2$. In the normalized family $R_{m,a}$, every zero lies on the unit circle for every real $|a|\le3/\sqrt2$. This includes $a=0$, the limiting normalized parameter.

[Hexagon 2612.00532](https://hexagonmath.org/abs/2612.00532) · [Read the proof (PDF)](paper/ono.pdf) · [LaTeX source](paper/ono.tex) · [Independent derivations and audit findings](AUDIT.md) · [Exact verifier](verification/verify.py)

Ono gives the normalized conjecture in Section 3.1. His introductory Conjecture 1.1 also admits negative $\alpha$ in its printed hypothesis. At $\alpha=-2$, the two zeros of $1+2T-2T^2$ have different moduli. The theorem above resolves the normalized conjecture and its positive-parameter formulation. [Ono’s 2012 paper, pp. 35 and 37](https://hdl.handle.net/2324/21933)

## How the proof covers the interval

| Normalized parameter | Argument |
| --- | --- |
| $-2\le a\le2$ | A factorial coefficient transform preserves unit-circle roots, counting multiplicities. |
| $a=3/\sqrt2$ | A beta integral and a change of variables express the endpoint polynomial through Euler operators that preserve real zeros. The calculation covers both even and odd $m$. |
| $2<a<3/\sqrt2$ | As $a$ decreases, a differential equation keeps the roots in the coordinate $x=z+1/z$ within $[-2,2]$. |
| $-3/\sqrt2\le a<-2$ | The identity $R_{m,-a}(z)=R_{m,a}(-z)$ transfers the positive result. |

## Reproduce the checks

With Python 3.11 or later, install SymPy in a virtual environment and run the verifier from the repository root.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install 'sympy==1.14.0'
python verification/verify.py
```

The script uses exact arithmetic. In particular, it checks the *entire* half-line $\alpha\ge2$ independently for $1\le m\le12$ using discriminants, resultants and root counts. Other checks compare the endpoint construction with Ono’s defining polynomial, verify the parameter equation symbolically in fixed degrees, and exercise the negative-parameter counterexample. The manuscript gives the proof for unbounded $m$.

Build the manuscript with `latexmk -pdf -outdir=build paper/ono.tex` from the repository root. The proof was developed in ChatGPT. Codex rederived and audited it and wrote the verification software for this edition.
