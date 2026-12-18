# Can two local lasers beat a global Rydberg exposure floor?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions (50% each) as problem proposers. 18 December 2026.

[Zhao et al., p. 11](https://arxiv.org/pdf/2611.07388v2#page=11) ask whether site-resolved fields can beat their certified global bound for an exact controlled-Z gate. We use perfect blockade, independent unit caps, arbitrary phases, no bandwidth cap and arbitrary finite duration. The same two fields act in the double-input sector. Our [eight-page note](proof.pdf) proves partial results, including a necessary illumination condition and a finite certificate characterization for a **strict** improvement. We have no general answer.

![Exposure bound and populations of the example](exposure.png)

The lower bound for site-resolved driving is above 2.48007936. Purely sequential illumination costs more than 3.50736. The example at right tests exact closure under different phase profiles; it costs about 2.93599139. The global comparison threshold is **2.931287735220**. The sample fails this threshold.

## Verify a candidate

Use CPython 3.12.3 and python-flint 0.9.0 (Arb/Acb). Work in this directory.

~~~sh
python3 -B verify.py candidate.json
~~~

For a tighter box or a longer pulse, allow more precision, for example **python3 -B verify.py --bits 512 candidate.json**. A success with no demo flag proves the existence of an exact gate in the supplied box below the strict threshold. A failure is inconclusive. The [checker](verify.py) uses (9) and (10) of the note. Supply a JSON object with exactly four keys:

- **duration**: positive total duration in inverse peak Rabi units.
- **phases**: a nonempty array of pairs of angles in radians. In each equal frame the two fields are $u_j=\exp(i\phi_j)$ as in (2).
- **free**: nine distinct integer offsets in the flattened list of phases, numbered from zero; offset $2k+j$ selects site index $j=0,1$ in frame $k$.
- **radius**: positive half-width in radians of the common box about the nine selected phases. All other phases are fixed.

Write duration, angles and radius as ordinary decimal **strings**, no exponent notation. The closure root need not itself be a terminating decimal. A common smooth envelope can convert the exact word into a smooth control with arbitrarily little extra cost; see section 5. Unlimited precision and frame count in the mathematical characterization do not imply a practical runtime guarantee.

## Reproduce the supporting results

~~~sh
python3 -B verify.py
python3 -B verify.py --demo example.json
python3 -B bound.py
python3 -B algebra.py
python3 -B independent.py
python3 -B figure.py
~~~

- [Example](example.json), [eight negative tests and interval output](verify.out). The demo flag uses the **looser** cap 2.936. Running **python3 -B verify.py example.json** must reject it.
- [Quadrature](bound.py) and [intervals](bound.out). [Symbolic identities](algebra.py) and [results](algebra.out) use SymPy 1.14.0.
- [Independent checks](independent.py) and [results](independent.out) use NumPy 2.5.5 and SciPy 1.18.1 as well as python-flint. The second exposure integral enclosure uses only real balls and monotonicity. The matrix exponential comparisons are floating diagnostics.
- [Figure](figure.py) uses Matplotlib 3.11.2. To regenerate a candidate with NumPy and SciPy, run **design.py** in a scratch directory; it writes example.json. [Design script](design.py) and [run](design.out). The smooth seed comes from [Locher et al., Table I](https://arxiv.org/pdf/2512.00843v2#page=23). The numerical search is not needed for verification and can vary with platform.
- [Proof source](proof.md), [layout](layout.tex), [research record](log.md) and [25 selected redacted events](trace.jsonl). The excerpts include failed trials, not just final checks. Rebuild with Pandoc and a TeX installation containing the layout packages:

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
~~~

The original global upper comparison can be replayed separately from [the authors' pinned package](https://github.com/wanda0929/Lowerbound_pub/tree/d1b6d68d8c0ca195e74c771af8d39c9ba3f925a1/certificates/cz-upper-bound-2.935875225844105-v1/). We used their reference data and interval checker, with their SHA256SUMS. We did not run the full global lower-bound package.

OpenAI Codex (gpt-6.3-astra xhigh) assisted the research and preparation. Original text, data and figure: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Cited works and external software remain under their own terms.
