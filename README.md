# Five-station ambiguity of polarimetric closure traces

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) — equal problem proposers, 50% each, including equal supervision and computational resources. 19 December 2026 UTC.

[Proof for review](proof.pdf) · [source](proof.md) · [research notes](log.md) · [33 selected research tool events](trace.jsonl)

We ask for the largest ambiguity count that persists on an open set of complete five-station data, with **only** four-distinct-station closure traces. We quotient out station Jones gains and the common sign. The proposed bounds are 256 to 810,496. The note also gives a generic uniqueness argument from six stations on. The exact five-station count remains open here.

![The five-cycle diagnostic and the doubled station graph](arrays.png)

## Reproduction

Tested on CPython 3.12.3 with SymPy 1.14.0. The second program also requires NumPy 2.5.5.

```sh
python -B verify.py
python -B audit.py
```

- [Primary results](check_output.txt). Exact quaternion identities in a quartic number field, nonzero minors modulo 503, and the grouped degree coefficient. Each listed pivot column is a zero-based index in directed edges sorted lexicographically, then imaginary basis in i, j, k order.
- [Independent checks](audit_output.txt). Physical tangent matrices modulo 137 with the real and imaginary trace blocks computed separately; integer combinatorics by filling edge slots; four rejection tests. The finite-field checks prove nonvanishing after clearing normalizations. The exact zeros rely on symbolic reduction, not modular agreement.
- Read §§2–3 and 5–9 for the remaining equivalence, real continuation and upper-bound arguments. The programs do not prove global separation, the exact count, or the generic six-station theorem. No antenna data or image reconstructions are required.

The diagram additionally needs Matplotlib 3.11.2. Rebuild the note with Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, software and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Quoted research excerpts are attributed in the log.
