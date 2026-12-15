# Strongly regular graphs with parameters (868,300,110,100)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25233831.svg)](https://doi.org/10.5281/zenodo.25233831)

Dylan Plummer and Anton Kovaľ. Version 1.0, 15 December 2026. Archived at [doi:10.5281/zenodo.25233831](https://doi.org/10.5281/zenodo.25233831).

## Results

- More than 2^206 pairwise nonisomorphic strongly regular graphs with parameters **(868,300,110,100)**, and as many with the complementary parameters **(868,567,366,378)**. [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab851-900.html) lists this pair as open (comments "S(2,10,280)?" and "pg(27,20,18)?").
- None of them is the block graph of a Steiner system S(2,10,280).
- The two examples have exactly 31 cocliques of size 28, so their complements are not point graphs of a partial geometry pg(27,20,18).
- Preprint: [`note/srg868.pdf`](note/srg868.pdf).

## Construction

- The base is the complement Q of Kovaľ's [srg(217,66,15,22)](https://doi.org/10.5281/zenodo.23454170), an srg(217,150,105,100) on the sites (i,x), i = 0..6, x ∈ F₃₁.
- Every site carries four vertices, labeled by H = {h ∈ {±1}³ : h₁h₂h₃ = 1} ≅ F₂².
- Every edge pq of Q carries one contact (a, b, ε). It joins (p,h) and (q,h′) when h_a·h′_b = ε.
- The contact matrix S, a signed matrix of order 651 on the pairs (site, coordinate), satisfies S² = 5S + 50I. Table 1 of the note gives it by 35 orbit representatives under a group of order 465.
- Lemma 2.1 of the note then gives A ≅ 2Q ⊕ 2S and A² = 200I + 10A + 100J. Each contact block is a hyperplane slab of F₂² × F₂², so this is the binary case of Kovaľ's hyperplane-slab template. It is also the case F = 4 of the lifting lemma of [srg(400,168,68,72)](https://doi.org/10.5281/zenodo.25157309), with its tiles replaced by one signed matrix. That paper lists the row (868,300,110,100) among its targets.
- Switching the signs at the sites gives the family of Theorem 5.1.

## Verify

```sh
./verify_all.sh                 # a few minutes; numpy, python-igraph, ortools
FULL=1 KOVAL=path/to/srg217_66_15_22_8c81bbd8e812ace3.g6 ./verify_all.sh   # adds pynauty/networkx and Kovaľ's file
PG=1 ./verify_all.sh            # adds Proposition 4.5 and the random members after it (about 30 minutes, 8 cores)
```

The script regenerates the four graph files with the original generator and compares them byte for byte. It then runs the standard-library pair-by-pair verifier and proof checker, followed by the independent checks in `verify/`. It stops at the first failure.

To load a graph:

```python
import networkx as nx
G = nx.read_graph6("graphs/srg868_300_A.g6")
```

In SageMath, `Graph(open("graphs/srg868_300_A.g6").read().strip())` loads the same graph.

## Layout

- `graphs/`: the two examples `srg868_300_A.g6` and `srg868_300_B.g6`, and their complements `srg868_567_*.g6`. Vertex 4(31i+x)+t is the label h_t at site (i,x), with h₀ = (+,+,+), h₁ = (+,−,−), h₂ = (−,+,−), h₃ = (−,−,+).
- `construct/`: the original programs, standard library only, with their recorded outputs:
  - `construct.py` writes the graph files; `adjacency('A', switch={...})` builds any member of the family.
  - `verify.py` checks every pair, the four-clique counts and two common-neighborhood colorings.
  - `proof_check.py` checks the matrix identities, the components, the clique obstruction and the finite counts. It uses the cruder bound 217·4⁴·2¹⁰¹ for Step 1 (enough for 2²⁰⁶) and orders the components differently, so its parity vectors read (1,0,0), (1,1,1).
  - `audit.py` computes automorphism groups (networkx, pynauty).
- `verify/`: independent checks written from the note (random members use fixed seeds, stated in each script):
  - `g6io.py` is a small graph6 reader.
  - `rebuild.py` rebuilds both graphs from Table 1 through Lemma 2.1 and compares them with `graphs/` bit for bit. It checks Proposition 3.1 on the seven orbit rows and on all rows, the G-invariance, the rotation direction on layer 0, and pseudo-random switchings.
  - `koval.py` rebuilds Kovaľ's graph from his Definition 2.1 and compares it with the complement of Q.
  - `structure.py` checks Proposition 3.3, |Aut Q| = 930, Table 2, Remark 3.2, Proposition 4.1 and Remarks 4.2 and 4.4: automorphisms, the fiber-preserving subgroups and the group G they induce, lift structures, the 2-rank, the K₄ counts, the involution t and B ≅ A switched on layer 0.
  - `cliques.py` checks Proposition 4.3, the unique 31-clique of Q (solver-free transversal search, plus CP-SAT).
  - `count.py` checks facts (a)–(f) of Section 5, the attained factor 4 and the final inequality.
  - `pg.py A|B` checks Proposition 4.5: the only cocliques of size 28 are the 31 full-site ones (CP-SAT with 8 workers by default; A takes about 8 minutes, B about twice as long).
  - `pg_random.py` checks the statements on random members after Proposition 4.5.
  - `verify_all.log` is the recorded output of `PG=1 ./verify_all.sh` (with version header); `pg.log` is its Proposition 4.5 part.
- `note/`: the preprint (`srg868.tex`, `srg868.pdf`; build with `cd note && pdflatex srg868 && pdflatex srg868`).
- `CITATION.cff`, `LICENSE` and `LICENSE-CC-BY-4.0.txt`.

## Credit

- The construction is the binary case of A. Kovaľ's hyperplane-slab template; for Paley fibers its blocks are the line incidences of [srg(833,416,207,208)](https://doi.org/10.5281/zenodo.23771335), where this kind of block is traced back to J. Yip. The base graph is from A. Kovaľ, *A strongly regular graph with parameters (217,66,15,22)*, [doi:10.5281/zenodo.23454170](https://doi.org/10.5281/zenodo.23454170).
- The contact matrix, the switching family and a first version of the counting argument were found by GPT 6.3 Astra (OpenAI).
- The independent audit, the lemma in the form of Section 2, the computations of Section 4, the verification scripts and a first draft of the note were produced with Claude Opus 5.5 (Anthropic).
- A. Kovaľ's independent verification (two checkers, the rebuild from the text, the clique and coclique computations) was also carried out with Claude Opus 5.5 (Anthropic).

## License

[CC BY 4.0](LICENSE).
