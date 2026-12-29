# Weak bonds and half transmission

[Research note](proof.pdf) · [source](proof.md) · [development and tests](log.md)

How much can one weaken each bond in a long fermion contact if the goal is half transmission across almost the entire band? The note bounds the least allowed coefficient in the logarithmic weakening by √(2 log 2) from below and 2√(log 2) from above. The precise threshold remains open.

## Reproduce the checks

Tested with Python 3.12.3 on Linux with extended precision available for NumPy longdouble.

```sh
python3 -m pip install python-flint==0.9.0 numpy==2.5.5 scipy==1.18.1 mpmath==1.3.0
sh run.sh
```

Compare with [output.txt](output.txt). Printed rounding can vary. Use normal Python with assertions enabled.

- Each row in [values.json](values.json) gives the number of bonds and four integers. Each integer m specifies an open interval with endpoints m/10¹⁰ and (m+1)/10¹⁰. The momentum order is π/6, π/4, π/3, π/2.
- [verify.py](verify.py) uses 192-bit real ball arithmetic. It encloses roots for the phase and multiplies transfer matrices of the **rescaled** contact in Sections 3–4 with the cutoff in Section 9. Its initial free portion has no effect on the transmission probability.
- [direct.py](direct.py) recomputes the values by bisection and backward wave matching. It compares the reversed contact at the reflected momentum, prints the band-center approximation, integrates nine finite crossing examples and checks rejection of 16 corrupted inputs. The center approximation is an asymptotic diagnostic. Numerical comparisons here use floating arithmetic.

Only the finite transmission intervals are certified by the program. The entropy threshold bounds and the exceptional response at the band center follow from the proofs in the note.

## Build the PDF

Use Pandoc and TeX Live with [layout.tex](layout.tex).

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions including equal supervision and computing resources. Text and data under CC BY 4.0. Code under Apache-2.0.
