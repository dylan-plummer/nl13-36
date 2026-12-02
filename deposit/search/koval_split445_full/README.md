# The (4,4,5) split on the five LS₅(12) hosts, no symmetry assumed: A. Kovaľ's search (24–25 November 2026)

This folder holds the code, inputs, outputs and logs behind A. Kovaľ's result that the (4,4,5) split is infeasible on
all five hosts X, Y, Z2, Z3, Z4 (`deposit/README.md`, section "The (4,4,5) split is infeasible on all five hosts").
The independent check of this result is in `../split445_full/`, which uses none of this code.

## Statement, exactly as computed

For each B ∈ {X, Y, Z2, Z3, Z4}, all srg(144, 55, 22, 20) of type LS₅(12), there is no LS₄(12) graph U inside
J − I − B with (B + 5I)(U + 4I) = 20J. No symmetry is assumed: the search runs over the trivial group, so it covers
every subgroup class. V = J − I − B − U is then automatically of type LS₄(12), so this is exactly "no (4,4,5) split
with B as its LS₅ class".

- Verdict: COMPUTED, COMPLETE INFEASIBLE for all five hosts. Each host is decided by two engines (table below).
- There are no proof certificates. SCIP works in floating point on integer data. A SAT engine with DRAT proofs was
  tried and dropped because it failed its n = 12 control (see "Engines tried and dropped").
- It says nothing about LS₅(12) graphs other than these five, or about other routes to NL₁₁(36) and NL₁₂(36).

**Naming.** The code names a type by the weights (m_B, m_U, m_V). The target, written (4,4,5) in the note and in
`deposit/README.md`, is called (5,4,4) here: B = LS₅, U = LS₄, V = LS₄. File names use `544`.

## Model (our derivation; `code/splitcore.py`)

- Write s_y = N_U(y) for the column of U at y. It is a 44-subset of the 88 B-non-neighbours of y.
- Column identities from (B + 5I)(U + 4I) = 20J: for x ~_B y, |s_y ∩ N_B(x)| = 16; for x ≁_B y, x ≠ y,
  |s_y ∩ N_B(x)| + 5[x ∈ s_y] = 20.
- A *candidate* for column y is a 0/1 solution of this system. The srg condition on U is pairwise in the columns
  (x ∈ s_y ⇔ y ∈ s_x, and |s_x ∩ s_y| = 16 if x ~_U y, 12 otherwise), so the problem is a binary CSP over the 144
  columns.
- V is automatic: on the complement of the all-ones vector, B = 12P_B − 5I and U = 12P_U − 4I with P_B P_U = 0, so
  V = 12(I − P_B − P_U) − 4I is of type LS₄(12).
- Candidates are enumerated at one vertex per Aut(B)-orbit and transported to all vertices along verified
  automorphisms; every transported column is re-checked against its own system (`expand_cand.py`).

## Engines (all our own code)

| file | role |
|---|---|
| `cand_run.py` (+ `splitcore.py`) | candidates per column, complete CP-SAT enumeration |
| `cand_dfs2.c` + `cand_dfs2_run.py` | independent exact DFS enumerator for the candidates (exact row-reduced linear rows, interval propagation); compares with the CP-SAT file |
| `mip_col.py` | SCIP (via OR-Tools pywraplp), model built from the definition: feasibility, or a count by no-good cuts (`count`) |
| `expand_cand.py` | transport of candidates along Aut(B), with an exact re-check of every column |
| `csp_mac.py` | CSP engine 1: maintain-arc-consistency backtracking over the columns; every solution exact-checked |
| `csp_cpsat.py` | CSP engine 2: CP-SAT support encoding, independent of csp_mac.py |
| `y_sub.py` | lean CP-SAT on a subset S of 40 columns (one support direction per pair, ExactlyOne per column); an INFEASIBLE sub-model proves the whole CSP infeasible |
| `aut_hosts.py` | Aut(B) generators and vertex orbits via nauty's `dreadnaut`; every generator is checked to be an automorphism |
| `refind.py` | is a known split among the CSP solutions, and how many Aut(B)-orbits do the solutions form |
| `y_desc.py`, `y_stab.py` | description of Y's 220 candidates (not used for the verdict) |
| `build_local.py` | the hosts: X and Y rebuilt from the written construction; Z2, Z3, Z4 decoded from `deposit/family/graphs/closure_Z*.g6` read as data |
| `controls_small.py`, `ls6_covered.py` | small control hosts: AG(2,8) parallel classes, order-6 Latin square graphs, the 6×6 rook graph |
| `hosts_match.py`, `z4_orbits.py` | written 30 Nov 2026 for this folder: input check and the Z4 erratum check (below) |

The file headers say "SPLIT445-1", the internal name of this search.

## Results on the targets (type (5,4,4), trivial group)

| host | \|Aut\| | orbit reps (orbit size) | candidates | engine 1 | engine 2 |
|---|---|---|---|---|---|
| X | 190 080 | 0 (144) | 0 | CP-SAT complete enumeration | DFS2: 0 (115,363 nodes); SCIP INFEASIBLE |
| Y | 660 | 0 (132), 11 (12) | 220, 220 | MAC over 144 columns: COMPLETE INFEASIBLE (root arc consistency keeps all 31,680 values; the search ends after 1 node) | lean CP-SAT on two random 40-column subsets: INFEASIBLE (12.3 s, 9.8 s) |
| Z2 | 120 | 0 (24), 1 (60), 6 (60) | 0, 0, 0 | CP-SAT complete enumeration | SCIP INFEASIBLE ×3 (DFS2 stopped at its 7200 s cap) |
| Z3 | 96 | 0 (96), 5 (24), 6 (24) | 0, 0, 0 | CP-SAT complete enumeration | SCIP INFEASIBLE ×3 (DFS2 stopped at its 7200 s cap) |
| Z4 | 480 | **0 (120), 7 (24)** | **0, 20** | CP-SAT complete enumeration | DFS2 agrees 0 / 20 (18.7 M nodes at vertex 0); SCIP INFEASIBLE at vertex 0, finds a solution at vertex 7 |

For X, Z2, Z3 and Z4 a whole Aut(B)-orbit of columns has no candidate, so MAC and the CP-SAT support model are
INFEASIBLE at once (`m_*544`, `s_*544`). On Y the full CP-SAT support model ran out of memory (`s_Y544.log`,
std::bad_alloc at the 8 GB limit, 4.5 M clauses); the 40-column sub-models replaced it.

Y's 220 candidates (`y_desc.log`, `y_stab.log`): closed under complement within the 88 non-neighbours; each
non-neighbour lies in exactly 110 of them; at vertex 11 the stabiliser has order 55 and 4 regular orbits on the
candidates, at vertex 0 order 5 and 44 regular orbits.

The column systems are consistent modulo 2, 3, 5, 7, 11 and 13 (`p_*544.log`), so there is no modular certificate;
the all-½ vector satisfies every real relaxation, so there is no LP certificate either. The obstruction comes from the
0/1 bounds.

### Erratum (Z4 and Z3 orbit representatives)

An earlier summary of this search, sent to the co-author, gave the Z4 representatives with their orbits
swapped ("0 (24), 7 (120)"). Correct: **vertex 0 lies in the 120-orbit, with 0 candidates; vertex 7 lies in the
24-orbit, with 20 candidates.** Checked on 30 November 2026 from the stored generators (`code/z4_orbits.py`,
`logs/z4_orbits.log`) and independently with pynauty. The verdict does not change: the 120-orbit has no candidate
column. The Z4 row of the table in `deposit/README.md` ("24: 20; 120: 0") is already correct.

The same slip on Z3, found on 1 December 2026: the earlier summary and the first version of this file listed the
Z3 representatives 0, 5, 6 against the sizes 24, 24, 96. Correct: vertex 0 lies in the 96-orbit, vertices 5 and 6 in
the two 24-orbits (stored generators and a second dreadnaut run). All three have 0 candidates, so nothing else
changes.

## Controls (same code path, weights as parameters)

| control | result | logs |
|---|---|---|
| X, type (5,3,5) | 12 candidates per column: CP-SAT at vertices 0, 77, 143 = DFS2 = Aut-transport = SCIP count 12. MAC COMPLETE: exactly 288 splits, all exact-checked, one Aut(X)-orbit (288 = 190 080 / 660); the known split F = R + C + T is among them, found unseeded. CP-SAT FOUND. | c_X535_*, d_X535, e_X535, m_X535, s_X535, refind_X535, mip_ctl_X535 |
| X, type (5,5,3) | the same: 12 per column, exactly 288 splits, one orbit, Y among them | c_X553_*, d_X553, e_X553, m_X553, s_X553, refind_X553 |
| AG(2,8), n = 8, type (4,2,3) | 10 candidates per column (CP-SAT = DFS2 = SCIP count); MAC COMPLETE: exactly 10 splits (= C(5,2)) | c/d/m/s_ag8_423, mip_ctl_ag8 |
| 6×6 rook graph, type (2,1,4) | 120 candidates per column (= 5!); Latin squares found (MAC stopped at 5), exact-checked | c/m/s_rook6_214 |
| planted infeasible, n = 6, type (3,1,3): order-6 Latin square graphs, which have no orthogonal mate (Tarry) | three squares (cyclic; a random square with 8 transversals; a square with every cell on a transversal, so infeasibility is only pairwise): COMPLETE INFEASIBLE in MAC and CP-SAT; candidates CP-SAT = DFS2 | c/d/m/s_LS6_*, controls_small, ls6_covered, mip_ctl_ls6 |
| exact target shape | Z4 vertex 7 (24-orbit): 20 candidates by CP-SAT, DFS2 and the SCIP count | c/d_Z4544, mip_ctl_Z4_7 |
| Y sub-model engine | on X (5,3,5) the same 40-column sub-model is OPTIMAL, not falsely infeasible | ysub_ctl_X535 |

In SCIP count mode the log line reads "SCIP=INFEASIBLE solutions=N": the final status after N no-good cuts.

## Engines tried and dropped (not used for any verdict)

- `cnf_col.py` (sequential-counter CNF, CaDiCaL, DRAT checked by drat-trim): right on the n = 6 and n = 8 controls,
  UNKNOWN at 300 s on the n = 12 control X (5,3,5) (`n_ctl_*`). Stopped; `n_X544.log` is empty.
- `cand_dfs3.c` (branching on free variables only): correct on the controls (12 and 220) but 60–75× slower
  (`d3_ctl_*`); stopped (`d3_Z4544.log` empty).
- `cand_dfs4_run.py` (DFS2 fed pairwise row differences): same node count as DFS2, 55× slower (`d4_ctl_X535`);
  stopped (`d4_Z4544.log` empty).
- `modp_cert.py`: no modular certificate exists (see above).
- n = 8 type (3,3,3) control: 15,728 candidates per column, aborted as too large (`c_ag8_333_ABORTED.log`); the
  (4,2,3) case is the n = 8 control.
- Not included: an earlier DFS version replaced by cand_dfs2, an unused CSP variant, FOUND verifiers that never ran
  (nothing was found), compiled binaries.

## Inputs (`data/`)

- `hosts.npz`: X, Y (and F, R, C, T, D of the construction) built by `build_local.py`; Z2, Z3, Z4 decoded from this
  repository's graph6 files. `logs/hosts_match.log` (30 Nov 2026) re-decodes the files at commit 01ad6e2 and finds
  them equal to the stored arrays; all five hosts are srg(144, 55, 22, 20). sha256 of the files read:
  - `deposit/family/graphs/closure_Z2.g6` `e3671bfc6a34c9e963785ceb006c5959a07004a5b6db197689b7d4ea83b490ed`
  - `deposit/family/graphs/closure_Z3.g6` `3600cbac1e8085016621545cb1078531969c192b01deeadaa5ae56eddf2c4ed6`
  - `deposit/family/graphs/closure_Z4.g6` `0843bb6dea72c498b61f058746bb131e1911a10ca7d9ad843b120ab5052b3083`
- `aut.npz`: Aut(B) generators and orbit representatives from `aut_hosts.py` (`logs/aut_hosts.log`).
- `small.npz`, `small2.npz`: the control hosts on 64 and 36 points.

Outputs: `cand_*` (CP-SAT candidates; `_rep` = representatives only), `dfs2_*`, `dfs3_*`, `dfs4_*` (C enumerators),
`m_*_sols.npz` (all MAC solutions of the controls), `s_*_sol.npy` (CP-SAT solutions of the controls). No 144-point
(5,4,4) split was ever found; every stored solution is a control split.

## How to rerun

- **Software used.** Python 3.12.3, NumPy 2.5.1, OR-Tools 9.15 (CP-SAT, and SCIP through pywraplp), nauty's
  `dreadnaut`, gcc. CaDiCaL and drat-trim only for the dropped SAT engine.
- **Paths.** The scripts were run with this folder at `/scratch/split445_2026_11_24` and Python at
  `/opt/ortools-venv/bin/python3`. The phase scripts set `S=...`; replace it, or place the folder there.
- **Build the DFS engine.** `gcc -O2 -o code/cand_dfs2 code/cand_dfs2.c`
- **Hosts.** `python3 -I code/build_local.py <path of deposit/> data/hosts.npz`, `code/controls_small.py data/small.npz`,
  `code/ls6_covered.py data/small.npz data/small2.npz`.
- **Order.** `phase0.sh` (aut and controls; `phase0b.sh` resumed it after the aborted (3,3,3) case), `phase0c.sh`,
  `phase1b.sh` (the five targets), then `phase2.sh` to `phase5.sh` (second engines, Y sub-models, SCIP).
  `phase2.sh`–`phase4.sh` were each stopped by hand after their dropped engine; the notes are in `logs/phase*.progress`.
- **Guard.** Each step runs under `code/guard.sh 5`: wait until the 1-minute load is below 5, then nice 19 and
  `ulimit -v 8000000`. The `*.guard` files only record those waits. The first target attempt used a guard that also
  waited for an unrelated job; it was stopped before any result, and those waits are the "gate closed" lines in
  `c_X544_rep.log.guard`.
- **The verdict alone.** For each host: `cand_run.py data/hosts.npz <H> 12 5 4 reps:data/aut.npz:<H> 7200 ...`, then
  `expand_cand.py`, `csp_mac.py`, `csp_cpsat.py` (the lines of `phase1b.sh`); for Y also `y_sub.py` (lines of
  `phase4.sh`); SCIP: `mip_col.py` (lines of `phase5.sh`).

## Runtimes

The last field of each log line, or "wall". Candidate enumeration per representative: 21–134 s (CP-SAT). DFS2:
6–406 s where it finished. MAC on Y: 111 s. SCIP: 15–103 s per column; counts on controls up to 456 s. The whole
search took about 7.5 CPU hours, one process at a time, of which about 4 hours were the two DFS2 runs on Z2 and Z3
that hit their 2-hour cap.

## Files

`SHA256SUMS` lists every file in this folder (`sha256sum -c SHA256SUMS` from inside it).
