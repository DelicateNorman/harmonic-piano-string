# Minimum added mass for harmonic partials on a stiff string

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each as proposers including equal supervision and computational resources. 19 December 2026 UTC.

[19-page proof for review](proof.pdf) · [source](proof.md) · [research log](log.md) · [28 selected research tool events](trace.jsonl)

How little mass can be added to a pinned stiff string to make its first N frequencies exactly proportional to the integers 1 through N? In a scaling where interaction with the other modes matters, we propose a sharp constant of about 0.1285004692. The note gives an upper construction, a matching lower bound for a restricted class and a weaker general lower bound. The question in Section 2 concerns all nonnegative mass measures.

![Position of the 16 masses, comparison of costs and effect of other modes](partials.png)

## Reproduction

Tested with CPython 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and mpmath 1.3.0. Keep assertions enabled.

```sh
python -B verify.py
python -B audit.py
```

- [Real-ball checks](check_output.txt). The verifier encloses the scalar constant and proves existence of a tuning of the continuum string for N = 16 at B = 1/32768. In verify.py the integer lists X and Y give positions divided by 10000 and mass centers divided by 10^12. Each mass is enclosed within 10^(-10) of its center. Exact harmonic ratios are guaranteed for a root inside this box. The example has total mass below 0.0068 times the unloaded mass. It need not be optimal.
- [Independent checks](audit_output.txt). High-precision shooting uses the rounded masses and the differential equation with jump conditions, with no Green function in that check. The linear tests recover positive atomic representatives. Each final row reports N and the scaled last-mode deficit, first without feedback then with all other modes in the single-atom calculation of Section 17. This does not test all N modes simultaneously. These computations are numerical.
- To rebuild the diagram after audit_output.txt and then the PDF use Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
