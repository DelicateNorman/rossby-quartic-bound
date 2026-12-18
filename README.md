# How close can an exactly resonant Rossby mode get to the zonal wavenumber axis?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) as problem proposers. 18 December 2026.

On the square torus at infinite deformation radius, let $(a,b)$ be a positive wavevector in a fully nonzonal, exactly resonant triad. Can $a/b^4$ be arbitrarily large? This question is due to [Peiwei Wu and Qian Peng](https://doi.org/10.5281/zenodo.24613761), after their [counterexamples](https://doi.org/10.5281/zenodo.24591008) to the coefficient in [Kopp's conjecture](https://arxiv.org/abs/1605.04637v3). See the [note](proof.pdf) for conventions and precise attribution. Our contribution is a **partial result for review** and a test for a class of possible negative answers.

![Comparison of the different orders of contact on a circle and an ellipse](contact.png)

The plot uses the first input divided by the output as a complex number, $(1+X-iY)/2$. On **any fixed line or conic defined over the rationals** in this plane there is a quartic bound. The circle on the left attains cubic growth, the ellipse on the right quartic. Only this ellipse and the two lines $X=\pm1$ require exponent four. The constants on the other curves can depend on the curve, and the use of Roth's theorem is ineffective. The general question remains open to our knowledge.

## Reproduce

From this directory, use Python 3.12.3 with SymPy 1.14.0; the independent arithmetic needs only the standard library. Leave assertions enabled.

~~~sh
python3 -B integer.py
python3 -B algebra.py
python3 -B orbit.py
python3 -B orbit.py sharp pell.json
~~~

- [integer.py](integer.py) checks direct rational frequency addition, primitivity and the Wu–Peng circle condition on five published counterexamples and 32 members each of the cubic and quartic examples. Printed floating-point ratios are for display only. [Results](integer.out).
- [algebra.py](algebra.py) checks the homogeneous identities, Taylor remainders, ellipse factors and eight example curves symbolically. [Results](algebra.out).
- [orbit.py](orbit.py) checks the example below and rejects eleven controls. [Results](orbit.out). The additional command **python3 -B orbit.py unbounded pell.json** must fail: the two growth orders are 4 and 1.
- [Proof source](proof.md), [PDF layout](layout.tex) and [plot script](figure.py). For the plot use NumPy 2.5.5 and Matplotlib 3.11.2. For the PDF use Pandoc and a TeX installation with the packages in the layout. For example:

~~~sh
python3 -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
~~~

## A sufficient orbit certificate

The [example](pell.json) expands the family in Wu–Peng, Theorem 3 of [the circle paper](https://doi.org/10.5281/zenodo.24613761), with $P=t$, $Q=n$. Supply a JSON object with exactly these keys:

- **D**: nonsquare integer greater than one; **seed**: positive integers $[P,Q]$; **unit**: integers $[U,V]$ with $U>1$, $V>0$ and $U^2-DV^2=1$.
- **a**, **b**, **x**, **y**: lists of integer triples $[c,i,j]$, representing sums of $cP^iQ^j$, with $i,j\ge0$ and $i+j\le40$.

Multiply the seed repeatedly by the unit in the real quadratic field. The checker reduces the cleared identity modulo $P^2-DQ^2=K$ for the seed norm $K$, checks eventual signs and nonvanishing, and compares growth orders. See section 7 for why the leading term cannot cancel. All claims concern sufficiently late iterates. Use **sharp** for quartic growth and unbounded $b$, **unbounded** for divergence of $a/b^4$. The latter would refute the proposed bound. A failed check says nothing about candidates outside this format. The orbit test does not verify the general analytic proof.

## Record and reuse

[Research record](log.md) and [20 selected, redacted events](trace.jsonl) include a failed test during development. PDF text extraction in the event excerpts can lose radicals and superscripts; use the cited manuscripts for equations. Tools include OpenAI Codex (gpt-6.3-astra xhigh). We independently checked examples in Python; we did not run the authors' Lean projects.

Original text, figures and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Cited works remain with their authors.
