# Exact cancellations in a self-gravitating shearing sheet

[Research note](proof.pdf) · [Source](proof.tex) · [Figure](cavities.png) · [Audit](audit.md) · [Development record](log.md)

Question: how many distinct azimuthal wavenumbers leave no outgoing spiral wave as the Toomre stability parameter approaches one from above? All positive wavenumbers enter the count.

The note gives an asymptotic location of the smallest cancellation, an associated lower bound on the total count, and a rigorous finite test finding at least four cancellations at Q=101/100. The upper count remains unresolved.

## Reproduce

Use Python 3.12 with python-flint, SciPy, SymPy, NumPy and Matplotlib. Tested versions were 3.12.3, 0.9.0, 1.18.1, 1.14.0, 2.5.5 and 3.11.2 respectively.

~~~sh
sh run.sh
python3 -B figure.py
latexmk -pdf -interaction=nonstopmode -halt-on-error proof.tex
~~~

The first command produces [output.txt](output.txt). Small numerical differences are possible across platforms. The final two commands rebuild the figure and note using TeX Live with newtx and Helvetica fonts.

- [signs.py](signs.py) checks [certificate.json](certificate.json) by real ball arithmetic with Taylor remainders and a tail estimate. A record is the integer triple (1000 h, lower endpoint, upper endpoint) for the full signed projection. The checker verifies alternating signs in increasing order with Q fixed and also tests 28 invalid inputs.
- [reverse.py](reverse.py) instead integrates a forced problem from the trailing end with two different cutoffs. These approximate results check the five enclosures. [figure.py](figure.py) uses the same formulation for the connecting curve.
- [identities.py](identities.py) checks the exact swing solutions, removed forcing, Wronskian and Gaussian transforms. Sixteen damped moments are tested by numerical ODE integration. The constant and proposed offset are evaluated with Arb.
- [actions.jsonl](actions.jsonl) contains selected timestamped technical excerpts from the work.

The rigorous finite conclusion is at least four distinct wavenumbers, without assuming that any bracket contains only one root. Neither a small residual nor a low minimum of the wave amplitude is used as a zero certificate.
