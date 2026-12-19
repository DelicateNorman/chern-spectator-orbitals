# Can more orbitals flatten a single Chern band?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), proposers, equal contributions (50% each): supervision and computing resources.

[Question and 16-page proof](proof.pdf) · [Combined text](submission/proof.md) · [Sources](context.md) · [Independent checks](checks.md) · [Verification protocol](verifier.md)

On the square lattice with hopping within a cell and to its eight neighbors, can one isolated upper band of Chern number one lie closer to energy one, with all remaining bands simultaneously closer to zero, than the two-orbital minimax benchmark $e=(49-20\sqrt6)/2$? The threshold and the strict question are defined independently of any conjectured lower bound.

**The general question is open to us.** We show that any improvement requires a nonvanishing mean weight outside every fixed two-dimensional orbital subspace. More precisely, for sufficiently small optimal leakage $L$ the worst error is at least $e+L/57$, uniformly over finite orbital counts. This last conclusion uses the classification in our [two-orbital submission under review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3404). The estimate near the benchmark (including arbitrary lower-level degeneracies) and the global antipodal-pair restrictions do not need that classification. This note concerns fixed upper rank one; [PC-90317](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90317) asks about growing rank.

### Reproduce

Run from this directory, with assertions enabled. Tested with Python 3.12.3, SymPy 1.14.0, python-flint 0.9.0 and NumPy 2.5.5.

~~~sh
python3 -B submission/active.py
python3 -B submission/column.py
python3 -B submission/interval.py
python3 -B submission/controls.py
~~~

Compare [output](check_output.txt). The first three scripts check finite parts of the proof. The last runs positive and adversarial controls for the [proposed verifier](submission/check.py), including a relaxed three-orbital diagnostic. The strict command below **should exit 1** for the sample. A certificate at a strict tolerance below the benchmark would answer yes. Failure does not prove no.

~~~sh
python3 -B submission/check.py submission/sample.json
~~~

Run **python3 -B render.py** with Pandoc, pdfLaTeX, newtx and Source Sans Pro installed to refresh the combined text and PDF.

### Provenance

[Work log](log.md) · [Selected redacted technical records](trace/actions.jsonl). These are timed tool input/output excerpts and public work notes, not a complete session. Early numerical experiments tested different normalizations and weights. The tenths table on p. 4 and the scripts in the submission directory supersede all exploratory values. Machine-specific command prefixes have been removed. Reproduction of the final checks needs no search or optimizer.

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, software, verification and writing. Additional tools: SciPy 1.18.1 for exploration, Black, GitHub CLI, curl, arXiv, DataCite, Crossref, Pandoc, pdfLaTeX and Poppler. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works retain their own terms.
