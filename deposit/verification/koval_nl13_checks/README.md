# Verification programs for the note: A. Kovaľ's checks of Sections 3–6

These programs are behind the paragraph "Independent verification by A. Kovaľ" of the note (`paper/nl13.tex`,
Section 7). They were written from the text of the note. No program of this repository is imported or run by them;
the graph6 files under `deposit/family/graphs/` are read as data, with a decoder written here.

The programs were written and run with Claude models (Anthropic), under A. Kovaľ's direction; see the note's statement
on the use of AI.

They were first run on 30 November 2026. The logs in `logs/` are from a second run of the files in this folder on
1 December 2026; apart from the timings they agree line by line with the first run, and the four files in `data/`
are byte-identical.

## What each program checks

| program | statement of the note | what it does |
|---|---|---|
| `check1.py` | Section 3: Lemma 3.1, Lemma 3.2, Proposition 3.3; Section 4: Corollary 4.2, Theorem 1.1 (order and orbits) | Rebuilds M_0, the 1-factorization, the vectors h_a, H, D, the permutation f and the spreads R, C, T from the text and tests every stated identity exactly: H symmetric, H² = 144I, D = srg(144,66,30,30); R, C, T pairwise orthogonal spreads, T-blocks cliques of D, the three printed preimage sets; {I, R, C, T, X, Y} a commutative association scheme (all 216 intersection numbers), F = srg(144,33,12,6), X, Y = srg(144,55,22,20). Aut X has order 190080 and rank 4 with orbital graphs R+T, X, C+Y; the stabilizer of the column spread has order 660. Builds the lift of Corollary 4.2 and checks srg(1296,481,172,182) on all pairs; the six choices of the two X-directions give isomorphic graphs; the automorphism group has order 47520 with orbits 108 + 1188. |
| `check1b.py` part B | Section 5 (the 38 graphs), Section 7 | Each of `nl13_0.g6` … `nl13_37.g6`: srg(1296,481,172,182) by an exact check on all pairs; automorphism group order and orbits by Traces; number of 4-cliques through every vertex. The 38 distributions are pairwise different; no group order is divisible by 1296. |
| `check1b.py` part C | Section 5 (local graphs) | The 27 + 5 + 89 files on 144 points are strongly regular with the stated parameters and pairwise non-isomorphic within each type (pynauty certificates); the rebuilt X, Y, F, D and `closure_Z2`–`Z4` are located among them. |
| `check1b.py` part D | Section 6 | The four displayed lifts have the spectra of NL_11(36) and NL_12(36) (exact eigenvalue tables). |
| `check1b.py` part E | Section 4, the fusion count | All 2^29 colourings of the product scheme: exactly six give NL_13(36), and they are the six choices of the X-directions. |
| `mk_gap.py`, `check3.g` | Section 3 (Aut X = M_12:2, spread stabilizer PSL(2,11)); Theorem 1.1 (the group) | GAP: Aut X has order 190080 and rank 4; its derived subgroup is M_12; the stabilizer of the column spread is PSL(2,11), lies in M_12 and fixes R and T; an element outside M_12 exchanges R and T. The automorphism group of the lifted graph is PSL(2,11) × (S_3 wr C_2): perfect residual PSL(2,11), its centralizer of order 72 with IdGroup [72, 40], trivial intersection, product of orders 47520. |
| `check2.py` | Proposition 5.1, Proposition 5.2 | From the rebuilt X and Y only: all 12-cocliques, all spreads, all nets of each host, their orbits under the automorphism group, and the host J − I − F' − B that each net leads to; the closure is five hosts (X, Y and three more, identified with `closure_Z2`–`Z4`). Then, for the 27 classes of net graphs F' of Y: all balanced quadruples, their orbits, and the lift of each orbit, identified with the 38 files by the 4-clique distribution: 28 of the first kind, 10 of the second, none unpaired, all 38 files reached and nothing else. |

## How to run

```
python3 -I check1.py  data                       # under a minute
python3 -I check1b.py <path of deposit/> data    # about 70 minutes
python3 -I mk_gap.py  data                       # writes data/check3.g (kept here as check3.g)
gap -q check3.g                                  # under a minute
python3 -I check2.py  data <path of deposit/>    # about 2 hours 15 minutes
```

Order matters: `check1.py` writes `data/local_FXY.npy` (F, X, Y, D, R, C, T as 0/1 matrices), `data/gensX.json` and
`data/gens_seed.json`; `check1b.py` writes `data/graphs38.json`; `check2.py` reads `local_FXY.npy` and `graphs38.json`.
The four files in `data/` are the ones written by the run whose logs are in `logs/`. `check1b.py` writes a temporary
dreadnaut input under `/tmp`.

Every check is an `assert` or a printed count; a failed identity stops the program.

## Software used

Python 3.12.3, NumPy 1.26.4, pynauty 2.8.8.1, nauty and Traces 2.8.8 (`dreadnaut`), GAP 4.12.1; Linux, one process.

## Files

`SHA256SUMS` lists every file in this folder (`sha256sum -c SHA256SUMS` from inside it).
