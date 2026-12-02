# Strongly regular graphs NL₁₃(36) = srg(1296, 481, 172, 182): construction, 38 graphs, checks

Joint deposit of D. Plummer and A. Kovaľ.

**Version 1.0 (2 December 2026), DOI [10.5281/zenodo.24760712](https://doi.org/10.5281/zenodo.24760712).**
- License: CC-BY-4.0. Title of the note: "New strongly regular graphs of negative Latin square type NL₁₃(36)".
- Since 0.7: Brouwer's table re-checked on 2 December 2026 (both orientations still `?`); DOI added.
- Since 0.6: A. Kovaľ's full (4,4,5) search package (`search/koval_split445_full/`: code, logs, data, his README with
  the Z3/Z4 orbit erratum, and its own SHA256SUMS) and his verification programs behind the paragraph in Section 7 of
  the note (`verification/koval_nl13_checks/`, with logs and a README that maps each program to the statement it
  checks), both from his branch ak-checks-2026-11-30 and unchanged; his construction paper cited as version 1.1; local
  paths removed from three raw logs (`search/small_groups/round1/run_0.log`, `search/schemes/nl344_brady_check/*.log`).
- Since 0.5: the host-X run of our (4,4,5) check, which was missing from `search/split445_full/check445.log` (same
  script; no column at any vertex); notation (PSL), dates and the M₁₂:2 coset description aligned with the note;
  A. Kovaľ's verification statement of 1 December 2026.
- Since 0.4: A. Kovaľ's Brady-host search for the negative-Latin-square (3,4,4) scheme
  (`search/schemes/koval_nl344_brady/`, his package unchanged, with its own SHA256SUMS), and our independent check
  (`search/schemes/nl344_brady_check/`).
- Since 0.3: A. Kovaľ's full (no symmetry) search showing that the (4,4,5) split is infeasible on all five hosts,
  with our independent check (`search/split445_full/`);
- also since 0.3: the finished scheme searches for the (4,4,5) and negative-Latin-square (3,4,4) local types
  (`search/schemes/`; no scheme found, not an exclusion).
- Since 0.2:
  - the repairs from A. Kovaľ's verification (§§1–3, novelty, references);
  - the record of that verification;
  - the negative-Latin-square route to NL₁₁ and NL₁₂.

## Results

| claim | status |
|---|---|
| srg(1296, 481, 172, 182) = NL₁₃(36), and its complement (1296, 814, 514, 506), exist | both orientations open (`?`) in Brouwer's table, checked 24 Nov 2026 (snapshot in `audit/`) and re-checked on 2 December 2026 |
| There are at least **38** pairwise non-isomorphic such graphs | `family/graphs/nl13_0.g6` … `nl13_37.g6` |
| None of the 38 is vertex-transitive | no automorphism group order is divisible by 1296 |
| By-products on 144 vertices: graphs with parameters LS₃(12), LS₅(12) and LS₆(12) | 27, 5 and 89 isomorphism classes; these rows were already known |
| One route to NL₁₁(36) = (1296, 407, 118, 132) and NL₁₂(36) = (1296, 444, 144, 156) | open; see "Open targets" |

Automorphism group orders of the 38 graphs (bliss and nauty agree with our independent nauty run in `audit/cert38.out`):

| order | 144 | 216 | 288 | 432 | 720 | 864 | 1080 | 2160 | 4320 | 23760 | 47520 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| graphs | 6 | 2 | 6 | 7 | 3 | 6 | 2 | 2 | 2 | 1 | 1 |

The original example, `seed/srg1296_481_172_182.g6`, is isomorphic to `nl13_0`. Its automorphism group is
PSL(2,11) × (S₃ wr C₂), of order 47520, with vertex orbits of sizes 108 and 1188.

## Construction

### 1. Amorphic schemes of Latin square type

Write LS_m(n) = (n², m(n−1), n−2+(m−1)(m−2), m(m−1)), with restricted eigenvalues n−m and −m. Let graphs R₁,…,R_s
on n² points partition the edges of the complete graph, with R_i of type LS_{m_i}(n).
- **Weights.** Counting degrees gives Σ m_i = n+1.
- **Orthogonality is automatic.** Within 1^⊥, each R_i = nP_i − m_i I, where P_i is the projection onto its
  (n−m_i)-eigenspace. For i ≠ j the graphs are edge-disjoint, so tr(R_iR_j) = 0. That forces tr(P_iP_j) = 0 and hence
  P_iP_j = 0. Here the eigenspaces are taken within 1^⊥, since both full eigenspaces contain the all-one vector.
- **The scheme.** So the P_i are orthogonal projections summing to I on 1^⊥. Hence {I, R₁,…,R_s} is an amorphic
  association scheme, and any union of classes has Latin square type of the total weight. This is Theorem 3 of
  E. R. van Dam, *Strongly regular decompositions of the complete graph*, J. Algebraic Combin. 17 (2003) 181–201.

We call (m₁,…,m_s) the *type* of the scheme.

### 2. The local scheme on 144 cells (type (1,1,1,5,5)), `seed/construct.py`

The symbols are V = F₁₁ ∪ {∞}, with quadratic residues Q = {1,3,4,5,9}.
- **Matching and sign vectors.** The matching M₀ = {∞,0} ∪ {{x, x/2} : x ∈ Q} and its translates M_a form a
  1-factorization of K₁₂. The sign vectors h_a are +1 on {∞} ∪ (a+Q) and −1 elsewhere.
- **The graph D.** The matrix H on V×V has blocks J on the diagonal and h_a h_aᵀ on the off-diagonal block {i,j} ∈ M_a.
  It satisfies H² = 144I, and D = (J−H)/2 is srg(144,66,30,30).
- **Spreads.** The rows R and the columns C are spreads of 12-cocliques of D. The diagonal together with the eleven
  translates of the graph of f is a spread T of 12-cliques, where f swaps ∞ and 0, sends x to −x on Q, and sends x to
  2x off Q.
- **The scheme.** R, C, T are LS₁(12), and X = D−T and Y = J−I−D−R−C are LS₅(12). Together they form an amorphic
  scheme of type (1,1,1,5,5); closure is also checked directly by `audit/scheme.py`.
  - The rows (resp. columns, transversals) give a spread of 12-cocliques (resp. 12-cliques) of D.
  - The centered indicator vectors of the 12 blocks of a spread span its 11-dimensional contrast space, and each lies in
    the −6 (resp. +6) eigenspace of D.
- **Relation to M₁₂.** X is the known rank-4 M₁₂:2 graph srg(144,55,22,20) on the 144 cosets of PGL(2,11) (M₁₂ itself
  has rank 5 on the cosets of PSL(2,11)).
  - References: Crnković, Mostarac and Švob, arXiv:2101.02790, Table 5; Brouwer, Ihringer and Kantor, Combinatorica 43
    (2023), the 4-vertex-condition table; Allen, arXiv:2510.25410.
  - Aut(X) has orbitals R∪T, X and C∪Y. Our scheme refines this rank-4 scheme, splitting R∪T into R + T and the
    66-valent orbital graph C∪Y, an srg(144,66,30,30), into C + Y.
  - So the new ingredient is a single object: a spread of twelve 12-cliques (grid transversals) in the M₁₂:2 graph
    srg(144,66,30,30), with stabilizer of order 660. We know of no earlier mention of such a spread, or of a scheme of
    type (1,1,1,5,5) or (3,5,5) on 144 points.

### 3. The lift to 1296 vertices

Let F = R+C+T and N = J−I−F. For the four parallel classes d of AG(2,3), let L_d join distinct collinear points. Pick
LS₅(12) constituents K_d with

  Σ_d K_d = 2N,

and put

  A = F ⊗ I₉ + Σ_d (I₁₄₄ + K_d) ⊗ L_d.

**Hypotheses.** It suffices that:
- F has the LS₃(12) spectrum;
- the four K_d are 0/1 matrices with the LS₅(12) spectrum;
- Σ_d K_d = 2(J − I − F), with the same F for all four directions.

The K_d need not commute or lie in one scheme.

**Proof.**
- **Plane decomposition.** R⁹ decomposes into the constant space and the four 2-dimensional spaces V_d, one for each
  direction d. On V_d, L_d acts as 2 and the other three L_{d′} act as −1. A is block-diagonal for
  R¹⁴⁴ ⊗ (constants ⊕ V₁ ⊕ … ⊕ V₄).
- **Degree.** A has row sum 33 + 4·2·56 = 481.
- **Plane constant space.** The induced operator is F + 2Σ_d(I + K_d) = 4J + 4I − 3F. It has eigenvalue 481 on the
  all-one vector, and 13 or −23 on 1^⊥ because F has the LS₃(12) spectrum.
- **Space V_d.** The induced operator is F + 2(I + K_d) − Σ_{d′≠d}(I + K_{d′}) = J − 2I − 3(N − K_d).
  - Here N − K_d is again of type LS₅(12). N = J − I − F has the LS₁₀(12) spectrum, and N − K_d is a 0/1 matrix
    edge-disjoint from K_d. Within 1^⊥ write K_d = 12P − 5I and N = 12Q − 10I. Then tr(K_d(N − K_d)) = 0 gives
    tr(PQ) = tr(P), so P ≤ Q. Hence N − K_d = 12(Q − P) − 5I, which is of type LS₅(12). Alternatively use the
    Hoffman-coclique argument of `docs/RESULTS_family.txt`.
  - The operator has eigenvalue −23 on the all-one vector, and 13 or −23 on 1^⊥.
- **Conclusion.** 481 is a simple eigenvalue and the only other eigenvalues are 13 and −23. So the graph is connected,
  A² = 299I − 10A + 182J, and it is strongly regular with the parameters NL₁₃(36).

**Fusions of the seed.**
- The original graph takes K_d = X for two directions and K_d = Y for the other two.
- An exhaustive finite computation (`audit/allS.py`) shows that exactly six fusions of
  (type (1,1,1,5,5)) × AG(2,3) give NL₁₃(36): every coloring of the six local relations by subsets of the five plane
  relations was tested.
- The six are equivalent under the action of AGL(2,3) on the four directions.

### 4. The family (`family/`)

- **Net closure.** Let B be one of the LS₅(12) graphs, and choose three pairwise orthogonal spreads of 12-cocliques of
  B. Their union F is LS₃(12), and C = J−I−F−B is again LS₅(12).
  - Iterating this operation from X or Y closes on five LS₅(12) graphs: X, Y, Z2, Z3 and Z4, with automorphism groups
    of orders 190080, 660, 120, 96 and 480.
  - Y carries 28 orbits of such nets (`family/anchored.py`, `closure.py`).
- **Lifts.** Every decomposition supplies constituents for the four directions; the balance condition must hold.
  Up to isomorphism, the lifts give 38 graphs:
  - 28 use a single complementary pair (B, C);
  - 10 mix two different pairs (`family/four_layers.py`).
- **Search space.** The enumeration is exhaustive for these five local graphs, their nets and this four-direction
  lift. It is a lower bound for the parameter set as a whole.

## Verification by A. Kovaľ (24 November 2026)

None of the deposit code was run.
1. **Rebuild of the seed.** The seed was rebuilt from the README text alone, with all intermediate claims confirmed:
   H² = 144I, D = srg(144,66,30,30), R and C coclique spreads, T a clique spread, X and Y = srg(144,55,22,20). The lift
   is srg(1296,481,172,182), isomorphic to `nl13_0`.
2. **The 38 graphs.**
   - All 38 files decode, with an independent graph6 decoder, to srg(1296,481,172,182); the A² check is exact on all
     pairs.
   - nauty gives 38 distinct canonical forms, so the graphs are pairwise non-isomorphic.
   - The automorphism group orders agree with the table above. Only `nl13_0` and `nl13_1` have two vertex orbits.
3. **The proofs.** Two independent referee readings found no error. Each first re-derived both lemmas blind from the
   statements, then read `docs/PROOF_seed.txt` line by line. The weaker hypotheses in §§1 and 3 come from these
   readings.
4. **Novelty.**
   - NL₁₃(36) does not appear in Brouwer's table (`?`), on arXiv, on Zenodo, or in Kovaľ's ledger.
   - All 171 complete negative records of Kovaľ's engines on this row and its complement are consistent with the 38
     graphs and their subgroups. The graphs lie outside every family those engines had closed.

**Update (1 December 2026), A. Kovaľ's statement for the note (§7 of `paper/nl13.tex`).** All checks on his side used
programs written from the text; none of the construction code was run. The seed was rebuilt from §§3–4 of the note
alone, with every identity of Lemmas 3.1–3.2 and Proposition 3.3 checked exactly. The 38 files are srg(1296,481,172,182)
by an exact check on all pairs; Traces gives the 38 groups, and the 4-clique
distributions are pairwise different. GAP confirms Aut X = M₁₂:2, the spread stabilizer PSL(2,11), and the group of
Theorem 1.1. The fusion count was repeated over all 2²⁹ colorings. Propositions 5.1 and 5.2 were recomputed from the
rebuilt X and Y, with the same hosts, net counts and 38 graphs. His programs for these checks are in `verification/koval_nl13_checks/`,
and his (4,4,5) package is in `search/koval_split445_full/`.

### Notes on `docs/PROOF_seed.txt`

- **Lines 75–77.** These use the fact that the centered block indicators span the contrast space (§2 above).
- **Lines 119–121.** The statement about the "full automorphism group" rests on the computed group order (nauty and
  bliss).

## Our independent checks (`audit/`)

| check | script | output |
|---|---|---|
| Rebuild of the seed from the written description only; identical to the stored graph6 | `rebuild.py` | `rebuild.out` |
| The 5 local relations form an association scheme with the stated spectra | `scheme.py` | `scheme.out` |
| All 38 graphs: A² identity on all pairs; 38 distinct nauty certificates; automorphism orders | `cert38.py` | `cert38.out` |
| The five LS₅(12) graphs: parameters, automorphism groups, clique number < 12, coclique number 12 | `local5.py` | `local5.out` |
| All six NL₁₃ fusions of the seed product | `allS.py` | `allS.out` |
| Scan of all 3- and 4-class local types × AG(2,3) for open 1296 rows | `bridge.py` (engine `prodenum.py`) | `typescan.out` |

These scripts were written separately from the construction code; `verify_srg.py` is a plain NumPy A² check.

## Open targets: NL₁₁(36) and NL₁₂(36)

**Latin-square-type local schemes.** The type scan shows which local amorphic types on 144 points, combined with
AG(2,3), reach open rows. Each listed type for NL₁₁/NL₁₂ fuses to (4,4,5), so (4,4,5) is the single target.

| local type | open rows reached |
|---|---|
| (4,4,5), (1,4,4,4), (2,2,4,5), (2,3,4,4) | NL₁₁(36), NL₁₂(36), and complements |
| (1,3,4,5) | NL₁₁, NL₁₂, NL₁₃ |
| (3,5,5), (1,2,5,5), (2,3,3,5) | NL₁₃ only |
| nets (1ᵏ, 13−k); (1,1,1,a,10−a) with a ≠ 5 | none |

**The (4,4,5) case.** This would split the complement of an LS₅(12) graph B into two LS₄(12) graphs U and V with
(B+5I)(U+4I) = 20J. Then:
- B⊗I + U⊗P + V⊗Q′ is NL₁₁(36);
- U⊗I + V⊗P + (B+I)⊗Q′ is NL₁₂(36).

Here P is the 3×3 rook graph and Q′ its complement.

The constituents U and V cannot be geometric when B is in the closure, since every B there has clique number below 12.

**Negative-Latin-square-type local schemes** (A. Kovaľ's sweep).
- **The route.** A local amorphic scheme of negative Latin square type (3,4,4) on 144 points, with the AG(2,3)
  directions grouped as [1,1,2], would also give NL₁₁(36) and NL₁₂(36).
- **Its classes** would be srg(144,39,6,12) = NL₃(12) and srg(144,52,16,20) = NL₄(12). Both graphs exist (PSL(3,3)
  rank 8; Brady 2025), but no such scheme is known.
- **Brady host (A. Kovaľ, 25 November 2026; `search/schemes/koval_nl344_brady/`).** No (3,4,4) scheme has Brady's
  srg(144,52,16,20) (the PDS in SmallGroup(144,68); the one in SmallGroup(144,126) is isomorphic) as one of its
  NL₄(12) classes. No symmetry is assumed; both orientations (other class NL₃ or NL₄) are COMPLETE INFEASIBLE by two
  CSP engines on the same candidate sets (4 candidate columns per vertex, counted also by SCIP), with controls on 16
  and 81 points (cyclotomic schemes) and planted infeasible hosts. The rank-8 PSL(3,3) scheme has no (3,4,4) fusion.
  A scheme containing the PSL(3,3) graph remains open, apart from the decided symmetric classes listed in his README.
- **Our independent check (`search/schemes/nl344_brady_check/`).** Own model from (B − 4I)(U − g_U I) = 4g_U J, none
  of Kovaľ's code (his `hosts.npz` is used as input and checked to be srg(144,52,16,20) exactly). For g_U = 3 and 4:
  4 candidate columns at vertex 0 (complete CP-SAT enumeration), transport by the 576 automorphisms agrees with direct
  enumeration at vertices 1 and 77, and root arc consistency empties every domain: COMPLETE INFEASIBLE, as in his run.
- **Whole-sweep result.** Kovaľ's sweep of "local amorphic scheme × directions of AG(2,3)" reproduces our type table
  (32/32). Outside n = 12 it reaches 16 further open rows, but each needs a local class of type NL₁(n) or a 4-net of
  order 6, so the construction gives nothing there.

**The (4,4,5) split is infeasible on all five hosts.** This result is A. Kovaľ's (29 November 2026). For each
B ∈ {X, Y, Z2, Z3, Z4} there is no LS₄(12) graph U inside J − I − B with (B + 5I)(U + 4I) = 20J. No symmetry is
assumed, so this supersedes the group-restricted tables below. The (4,4,5) route through the closure is therefore
closed. Other LS₅(12) graphs and other routes to NL₁₁(36) and NL₁₂(36) remain open.
- **Method.** For a vertex y, the column s_y = N_U(y) is a 44-subset of the 88 B-non-neighbors of y. The identity
  gives |s_y ∩ N_B(x)| = 16 for x ~_B y, and |s_y ∩ N_B(x)| + 5[x ∈ s_y] = 20 for every other x ≠ y. The candidate
  columns are enumerated at one vertex per Aut(B)-orbit. Then the pairwise conditions are imposed: x ∈ s_y ⇔ y ∈ s_x,
  and |s_x ∩ s_y| = 16 or 12.
- **Kovaľ's verdicts** rest on two or three engines that agree: CP-SAT, an independent C search and SCIP. They carry no
  proof certificate.
- **Our independent check** (`search/split445_full/`) uses our own model and none of Kovaľ's code.

| host | \|Aut\| | candidate columns per orbit | result |
|---|---|---|---|
| X | 190 080 | 144: 0 | no column at any vertex |
| Z2 | 120 | 24, 60, 60: 0, 0, 0 | no column |
| Z3 | 96 | 24, 24, 96: 0, 0, 0 | no column |
| Z4 | 480 | 24: 20; 120: 0 | no column on the 120-orbit |
| Y | 660 | 12, 132: 220, 220 | arc consistency alone removes nothing; fixing any of the 220 values of one column and propagating wipes out, so the complete search (MAC) ends at the root |

- **Controls.**
  - With weights (5,3,5) the same code finds 12 candidate columns per vertex of X. The complete search finds exactly
    288 splits, all verified, and Y is among them, as in Kovaľ's control.
  - Candidates transported by automorphisms agree with direct enumeration at random vertices.

**Solver exclusions so far for (4,4,5).** These are finite and group-restricted.
- `search/large_groups/`: every color-preserving subgroup of Aut(B) of order ≥ 32, for B ∈ {X, Y, Z2, Z3, Z4}
  (125 classes): infeasible.
- `search/small_groups/`: orders 2 to 31 (286 classes); see `search/small_groups/STATUS.md`.
  - 149 classes infeasible, including every class of order 16 or more; no subgroups have orders 13 to 15.
  - So no color-preserving subgroup of order >= 13 leaves a split invariant, for any of the five hosts.
  - 137 classes, all of order <= 12, were undecided at 300 s. No split was found.

**Scheme searches (all three classes at once, finished 25 November 2026).** These look for the whole local scheme
rather than a split of a fixed host. They found no scheme of either type. The searches have time limits, so this is
not an exclusion.

| search | (4,4,5), Latin square type | (3,4,4), negative Latin square type |
|---|---|---|
| Cayley schemes over all 197 groups of order 144; classes are unions of orbits of a cyclic A ≤ Aut(G), \|A\| = 2–36, 120 s per cell | 13 592 cells infeasible, 1 907 unknown | 13 673 cells infeasible, 1 826 unknown |
| groups with every cell infeasible | 27 of 197 | 27 of 197 |
| orbital colorings of a prescribed group H on 144 points, 300 s per group | 88 subgroup classes of order ≥ 48 of Aut(B), B ∈ {X, Y, Z2, Z3, Z4}: 62 infeasible, 26 unknown | 33 subgroup classes of order ≥ 24 of PSL(3,3):2 on 144 points, plus the 160 classes of order ≥ 24 of Aut(B): 89 infeasible, 104 unknown |

In particular, (4,4,5) is infeasible under PSL(2,11) and M₁₂:2, and (3,4,4) under PSL(3,3) and PSL(3,3):2.

Controls, with the same engines:
- Cayley, Latin square type: rebuilds the amorphic schemes on F₂⁶ (3,3,3), F₃⁴ (3,3,4) and C₁₂×C₁₂ (1,1,11), (1,2,10).
- Cayley, negative Latin square type: rebuilds an NL (2,2,4) scheme on F₃⁴. Its classes have eigenvalues 20, 2, −7 and
  40, 4, −5, as required.
- Orbital: PSL(2,11) rebuilds the seed's (1,1,1,5,5) scheme and its fusions (3,5,5) and (1,2,5,5).
- Every solution is checked independently by building the Cayley matrices and testing all products.

The engines, GAP exports, prescribed groups, run commands (`run.sh`) and logs are in `search/schemes/`.

## Layout

| path | contents |
|---|---|
| `seed/` | the original construction (`construct.py`), its graph6, and the audit and symmetry scripts with outputs |
| `family/` | replay of the 38 graphs and the 121 local graphs from the seed, net indices and permutations; `graphs/` (plus `closure_Z2–Z4.g6`, the host labellings used by the subgroup generators); `SHA256SUMS`; catalog JSON; subgroup generators |
| `audit/` | the independent checks above, with a snapshot of Brouwer's table used for row status |
| `search/` | the (4,4,5) split searches: `large_groups/` (order ≥ 32; models run from `family/check_subgroup_splits.py`), `small_groups/` (order ≤ 31, `drive2.py PART NPARTS SECONDS`) |
| `search/split445_full/` | independent check of Kovaľ's full (4,4,5) split search: candidate columns per orbit, Y CSP (arc consistency + complete MAC search), (5,3,5) positive control |
| `search/koval_split445_full/` | A. Kovaľ's full (4,4,5) split search: code, logs, data, his README (with the Z3/Z4 orbit erratum) and SHA256SUMS |
| `verification/koval_nl13_checks/` | A. Kovaľ's verification programs (rebuild of Sections 3–4 from the text, the 38 files and local graphs, spectra, the 2²⁹ fusion count, GAP checks, Propositions 5.1 and 5.2), with logs and README |
| `search/schemes/koval_nl344_brady/` | A. Kovaľ's (3,4,4) search with the Brady and PSL(3,3) hosts: code, data, logs, his README and SHA256SUMS |
| `search/schemes/nl344_brady_check/` | our independent check of the Brady-host verdict (`brady_check.py`, two logs) |
| `search/schemes/` | the whole-scheme searches for (4,4,5) and NL (3,4,4): Cayley (`amorphic_cayley.py`) and orbital (`amorphic_orbital.py`) engines, GAP exports, prescribed groups, logs |
| `docs/` | the original working notes (`PROOF_seed.txt`, `RESULTS_family.txt`) |

## Reproduce

Use Python 3 with NumPy. Some steps also need igraph, pynauty, NetworkX, SciPy, OR-Tools and GAP.

    cd family && python construct_family.py /tmp/nl13-rebuilt     # rebuilds all 159 graph6 files, checks SHA-256
    cd family && python audit_catalog.py                          # standard library only: all pairs of all files
    cd family && python verify_distinct.py                        # 38 distinct 4-clique histograms
    cd audit  && python rebuild.py && python scheme.py && python cert38.py 0 1

## Provenance and use of AI

- **Who did what.** The constructions and the family enumeration were proposed by GPT-6.2 Astra. Claude Opus 5.5
  audited them independently, wrote the scripts in `audit/` and drafted this README. The authors have verified and
  finalized all results.
- **Related work.**
  - Bush-type Hadamard matrices of order 144 with rank-one blocks go back to Kharaghani (Ars Combin. 19 (1985);
    Electron. J. Combin. 7 (2000) #R1). Here the block circulant is replaced by the Latin square of a
    1-factorization.
  - For the lift, the closest prior method may be the product constructions of negative-Latin-square-type partial
    difference sets: Polhill, Electron. J. Combin. 15 (2008) #R125; Polhill, Davis and Smith, Des. Codes Cryptogr.
    68 (2013).
- **Credit.** The local question was motivated by Kovaľ's Bush-type Hadamard construction (Kovaľ, "Strongly regular
  graphs on 306, 400, 576, 784 and 1296 vertices from multi-orbit coset fusion and Bush-type Hadamard matrices",
  version 1.1, doi:10.5281/zenodo.24653995). The modular matching adds a third spread, of the opposite sign.
