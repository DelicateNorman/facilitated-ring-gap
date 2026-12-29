# How much does a second active neighbour help?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as problem proposers.

[Proof and question](proof.pdf) · [Text](proof.md) · [Log](log.md) · [Selected actions](actions.jsonl)

The note compares the spectral gaps of two versions of a one-spin facilitated model on a ring of N sites, at defect density 1/N. It derives the first two terms in their difference. The open question asks what happens at the remaining scale of order N to the power minus five. The proof uses the finite inverse comparison and reference spectrum from [Eriksson's preprint](https://airr.science/papers/ARR-2026-5KJF7KDFN58S5AHG/ARR-2026-5KJF7KDFN58S5AHG-v1.pdf).

## Reproduction

Run from this directory. Tested with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and mpmath 1.3.0.

~~~sh
python3 -m pip install python-flint numpy mpmath
sh run.sh
~~~

Compare against [output.txt](output.txt). The checks concern finite systems and auxiliary identities. The asymptotics in Sections 1–8 are proved analytically.

* [verify.py](verify.py) checks [roots.json](roots.json) for both dynamics at each size from 5 through 9. The integers specify lower endpoints in units of 10 to the power minus eleven, with width one unit. The verification uses the full nonempty state spaces, integer characteristic polynomials and two exact coefficient tests explained in Section 9. Forty altered bounds are tested for rejection.
* [audit.py](audit.py) independently builds symmetric tensor-product matrices on all configurations, checks the empty-interval mode, tests the contact calculation in exact arithmetic, counts incidences in a finite wedge subdivision, tests angle insertion and discrete angular sums, and recomputes the Poisson constants at high precision.

To rebuild the proof use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

Text and data under CC BY 4.0. Code under Apache-2.0.
