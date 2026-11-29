# Release note — version 1.0.1 (2026-11-29)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24647522.svg)](https://doi.org/10.5281/zenodo.24647522)

**Cite as:** Benjamin Weisz, *Quasi-polynomial ceilings of the two-hub Euclidean-price template for arithmetic circuit lower bounds*, Zenodo, 2026. doi:[10.5281/zenodo.24647522](https://doi.org/10.5281/zenodo.24647522) (all versions); version 1.0.1: doi:[10.5281/zenodo.24647523](https://doi.org/10.5281/zenodo.24647523).

Changes in 1.0.1 (2026-11-29): release date corrected to 2026-11-29 (the actual publication date); Zenodo metadata file `.zenodo.json` added. No change to any statement, proof, script or output.

**Title.** Quasi-polynomial ceilings of the two-hub Euclidean-price template for arithmetic circuit lower bounds
**Author.** Benjamin Weisz
**Form.** Standalone note (12 pages) with exact-arithmetic scripts and their recorded outputs.

## What it contains

The two announced (not peer-reviewed) VP ≠ VNP proofs, Anthropic's "VP ≠ VNP over every field" (its flat case) and
OpenAI's "Paths, trees and grids separate Valiant's hierarchy", share one core argument: low-rank terms over balanced
cuts, two hubs per term at Euclidean price sites, and a summation penalty. The note isolates this argument as a template
and proves:

- **Theorem 1 (grids).** With OpenAI's placement the template proves at most log₂R < w√r < w(w+1)^{1/4}; with any
  Euclidean placement at most log₂R < w² + w/5 (w = log₂q, r×r grid, r ≥ 5).
- **Theorem 2 (any graph with at least 25 vertices, any placement).** log₂R < 2Δ²w², hence log₂s < 2(log₂N_var)². The
  averaging step is stated informally in the OpenAI Hamiltonian-cycle paper (§1.3); the note makes it explicit, with
  constants.
- **Theorem 3 (classes with shared hubs, local labels, relayed indices).** log₂R < 1.5Δ²w² + 2√2·Δw.
- **Theorem 4 (split terms, formal degree d+1).** For a term split at an interior (degree-4) slot of the grid
  configuration, the split-feeding construction saves at most w(2 − √6) < 0. Exact certificates show negative maxima
  for the 3×3 grid and for Anthropic's E.10 configuration with 4 ≤ k ≤ 8; large k is open. Remark 10: other treatments
  of split terms (absorbing the split slot into the rank) are not excluded.
- **Remarks.** The complete-network route (capped at 2^{(log m)²/2+O(log log m)}); the contracting case of the Anthropic
  paper, read off the printed hypotheses of Lemma K.3 / Theorem K.6 (not a theorem about the method).
- **Faithfulness (§3).** Each template assumption is matched to the exact lemma of each paper, with a verbatim quotation
  and page. For the Anthropic flat case the ceilings concern the exactly Euclidean (δ → 0) form of its inequalities. A
  table lists what is not covered (OpenAI Hamiltonian-cycle paper Parts I and II, the Anthropic contracting case, OpenAI
  Theorems 5.1/6.1, non-Euclidean prices).
- **Novelty (§9).** States which works were read in full or in part; no novelty claim beyond the explicit ceilings and
  Theorem 4.
- **Status (§10).** Produced with AI assistance under the author's direction; not peer reviewed; no human has checked it.

## Files

```
paper/price_ceilings.tex      LaTeX source
paper/price_ceilings.pdf      compiled with Tectonic 0.17.0
code/m2_grid_ceiling.py       Lemma 3, row cut, table of ceilings (Theorem 1)
code/m2prime_check.py         sampling identity (Lemma 6), graph instances, final inequalities (Theorem 2)
code/m2pp_identity.py         local-label identity (Lemma 7)
code/hubcert.py               exact certificate tool (rational dual certificate / rational primal upper bound)
code/hubtests.py              saving of every 3x3 cut, Remark 9 counts, split checks of Section 6 (Theorem 4)
code/ceiling_arith.py         exact constants used in Theorems 3 and 4
out/m2_grid_ceiling.txt, out/m2prime_check.txt, out/m2pp_identity.txt, out/hubtests_release.txt, out/ceiling_arith.txt
LICENSE (Apache-2.0, code), LICENSE-DATA (CC BY 4.0, paper, outputs, documentation), NOTICE
RELEASE_NOTE.md, MANIFEST_SHA256.txt
```

## How to check

```
pip install numpy scipy          # only hubcert.py's search uses them; all assertions are exact
cd code
python m2_grid_ceiling.py ../out/m2_grid_ceiling.txt
python m2prime_check.py   ../out/m2prime_check.txt      # ends with "ALL OK: True"
python m2pp_identity.py   ../out/m2pp_identity.txt      # "ALL OK: True"
python ceiling_arith.py   ../out/ceiling_arith.txt      # "ALL OK: True"
python hubtests.py ../out/hubtests_release.txt ti t7_3 t7_4 grid3 knet4 knet5 knet6 knet7 knet8   # appends; start from an empty file
sha256sum -c MANIFEST_SHA256.txt
```

The recorded outputs are reproduced byte for byte by the commands above. hubtests takes a few minutes on a desktop
computer.
