# Amorphic scheme of negative Latin square type (3,4,4) on 144 points: search with the Brady hosts (25 Nov 2026)

## Statement, exactly as computed

**Brady host.** No partition of K_144 into NL_3(12) + NL_4(12) + NL_4(12) has the srg(144,52,16,20) of Brady et al.
as one of its NL_4(12) classes. No symmetry is assumed. That srg is the Cayley graph of their PDS in
SmallGroup(144,68); the PDS in SmallGroup(144,126) gives an isomorphic graph.
- Both orientations are decided: host = an NL_4 class with U = NL_3 (type (4,3,4)), and with U = NL_4 (type (4,4,3)).
- Verdict: COMPUTED, COMPLETE INFEASIBLE, by two CSP engines on the same candidate sets.
- There is no certificate. The candidate count was cross-checked by SCIP, which works in floating point.

**L3(3) host.** srg(144,39,6,12) is the L3(3) graph. The three Brady PDS graphs in SmallGroup(144,182) are isomorphic
to it.
- **Full layer: UNKNOWN.** Column 0 alone has at least 5,836 candidate columns; the enumeration had not finished at
  1800 s.
- **Symmetric layer**, for subgroups H of Aut = L3(3):2 (order 11232), with the scheme required to be H-invariant:
  - Classes 1-11 (orders 11232 down to 78) are INFEASIBLE in engine 3 (CP-SAT). Engine 1 also finds 0 srg U there.
  - SCIP agrees on classes 1-5 and 8.
  - Classes 12, 13, 14, 16 and 21 are complete in engine 1 with 0 srg U. Class 16 is also INFEASIBLE in engine 3.
  - Classes 18 and 23 are INFEASIBLE in engine 3 (CP-SAT) only.
  - All other classes up to 36 are UNKNOWN at 60-180 s. Classes 37-78 were not run.
  - Class numbers are positions in `data/subs_L33_3.txt`, i.e. GAP `ConjugacyClassesSubgroups` of Aut(L33_3), with
    the generators listed there. The same holds for `data/subs_BR68_1.txt` on the Brady host.

**Fusions.** The rank-8 L3(3) scheme (L3(3) on the 144 cosets of 13:3) has five symmetrised classes, of valencies
26, 26, 13, 39 and 39.
- Its only srg unions are one 39-class and its complement.
- There is no (3,4,4) fusion.

**Cayley layer.**
- SmallGroup(144,182) hosts with U = NL_4: 8 linear solutions each, none of them srg.
- SmallGroup(144,68) and SmallGroup(144,126) with U = NL_3: the linear system is infeasible.

**What this does not say.** It says nothing about schemes whose NL_4 classes are other, unknown srg(144,52,16,20).
A (3,4,4) scheme containing the L3(3) graph is still open, apart from the decided symmetric classes. If one exists,
neither of its NL_4 classes is the Brady graph.

## Model (our derivation; code/nl_selftest.py checks every parameter set used)

**Parameters.** NL_g(n) has k = g(n+1), eigenvalues r = g and s = g - n, lambda = g^2 + 3g - n and mu = g(g+1).
These are the Latin square formulas with (n, m) replaced by (-n, -g). The split engine is therefore called with
signed arguments n = -12, m_B = -g_B, m_U = -g_U.

**Identity.** For a host B and a part U inside the complement of B: (B - g_B I)(U - g_U I) = g_B g_U J. Write s_y for
the neighbourhood of y in U.
- (3,4,4): for x ~_B y, |s_y & N_B(x)| = 16. For x !~_B y, x != y, |s_y & N_B(x)| - 3 [x in s_y] = 12.
- (4,3,4): 15, and -4[...] = 12.
- (4,4,3): 20, and -4[...] = 16.

**Candidates and the CSP.** A "candidate" for column y is a set s_y of the right size inside the B-non-neighbours of y
that satisfies these column identities. The srg condition on U is pairwise in the columns: |s_x & s_y| = lambda_U or
mu_U, plus symmetry. So the problem is a binary CSP over the 144 columns.
- V = J - I - B - U is then automatically of NL type, by the projection argument on the three s-eigenspaces.
- Candidates for U = NL_3 and for U = NL_4 correspond by complementation inside the B-non-neighbours.

**Engines** (all our own code):
- `cand_run.py`: candidates per column, by complete CP-SAT enumeration.
- `cand_dfs2.c` with `cand_dfs2_run.py`: an independent exact DFS enumerator for the candidates, using exact
  row-reduced linear rows.
- `mip_col.py`: SCIP no-good count of the candidates.
- `expand_cand.py`: transports candidates along verified automorphisms, and re-checks every transported column.
- `csp_mac.py`: MAC backtracking.
- `csp_cpsat.py`: a CP-SAT support encoding, independent of csp_mac.py.
- Symmetric layer, for an H-invariant scheme with variables on H-orbitals:
  - `sym_layer.py` (engine 1): enumerates the linear solutions, then tests srg;
  - `sym_layer2.py` (engine 2): a DFS;
  - `sym_layer3.py` (engine 3): the orbital model with the srg condition built in, solved by CP-SAT or SCIP.
- `full_model.py` / `full_target.py`: a whole-matrix model, used for controls only (see below).

Engine origin: the column, candidate and CSP engine (`splitcore.py` and the files whose header says "SPLIT445-1") was
written for an earlier split search of ours on Latin square type. It is reused here unchanged, with signed arguments.

## Hosts (`data/hosts.npz`; each one exact-checked as an srg in `logs/build_hosts.log`)

| key | graph | source | Aut |
|---|---|---|---|
| L33_3 | srg(144,39,6,12) | L3(3) on the cosets of 13:3, rank 8 (GAP, code/l33_build.g); class 3 of the scheme | 11232, vertex-transitive |
| BR182_1..3 | srg(144,39,6,12) | PDS of Brady et al. in SmallGroup(144,182) | isomorphic to L33_3 |
| BR68_1 | srg(144,52,16,20) | PDS of Brady et al. in SmallGroup(144,68) | 576, vertex-transitive |
| BR126_1 | srg(144,52,16,20) | PDS of Brady et al. in SmallGroup(144,126) | isomorphic to BR68_1 |

- **Brady PDS data.** The data are the published files of the public repository github.com/42ABC/PDS_local, at
  commit b502f403a41d68417aadf4733f79f4ee1b89c0c0. code/build_hosts.py reads them as data. sha256 of the files read:
  - results/AllPDSsSorted.txt `dc0ee7313a02481c318c0b33a1cf9ac07dd042546bb2ed7db27a37cc305eedb6`
  - tablesAll/table144_68.txt `00a3bdb074f6b683ee791d77a87a20f9a249d96e8214f297b67b8ac7339bd9a9`
  - tablesAll/table144_126.txt `f4b55a4b6814e05b90773c3708cc95acb320ee21b97c4ef7856fdebdfba1aff7`
  - tablesAll/table144_182.txt `b75d82df59428f3234ed4e485e5ec741989e94e487afebb0a6f6393d57681808`
- Reference: Brady et al., arXiv:2406.09550.
- **Control hosts** (`data/small.npz`, built by code/build_small.py): the cyclotomic classes of GF(16) (e = 3, three
  Clebsch graphs) and of GF(81) (e = 4, classes srg(81,20,1,6)), with the unions C0+C1 and C0+C2 (Paley).
- **Planted infeasible hosts** (`data/split445_small2.npz`): order-6 Latin square graphs with no orthogonal mate (Tarry),
  in three variants.
- sha256 of the inputs:
  - hosts.npz `64f02a790df4a5073664b1644046e4272caed326d74fcb69b01f0aa5e1eaad4f`
  - small.npz `e6001d8d0deaca7d5b82087cfe952dea097defee6afa3a5d199b8cee35800592`
  - split445_small2.npz `a34d1598ac2dcdfe24f5b6888f035428319f67900d4d95019b3772a41c4d1e5e`
  - l33_gens.txt `0c9bf1251da390b196395fa1305b584dd68c3acfe54f8888cc28afbf5d6ed696`
  - Every file in the package is listed in SHA256SUMS.

## Controls (same code path, with the weights as parameters)

| control | result | logs |
|---|---|---|
| n = 4, Clebsch host GF16_C0, type (1,1,1), no symmetry | 12 candidates per column (CP-SAT = DFS); MAC finds exactly 72 splits, as does the independent whole-matrix edge model; orbits 60 + 12; the cyclotomic split is among them | c_n4, d_n4, m_n4, s_n4, f_n4, x_n4 |
| n = 4, trivial group through engine 1 | 72 linear solutions, all 72 srg (a third count) | e1triv_n4 |
| n = 4 symmetric layer | 2 splits (order 80), 12 (translations); CP-SAT = SCIP | s3_cpsat_n4, s3_scip_n4 |
| n = 9, NL_4-type host GF81_C0+C1, type (4,2,2), no symmetry | 12 candidates per column (CP-SAT = DFS = transport); MAC finds exactly 12 splits, one Aut-orbit; C2 and C3 among them; found unseeded | c/d/m/s/x/e/k_n9_C01_422 |
| n = 9, Paley host C0+C2, type (4,2,2) | 18 candidates per column, exactly 2 splits | c/m/s_n9_C02_422 |
| n = 9 symmetric layer | C0 (2,2,4): 3 (order 1620) / 198 (translations); C0+C1: 2 / 12; C0+C2: 2 / 2; CP-SAT = SCIP | s3_*_n9_* |
| planted infeasible (order-6 Latin squares without mate, three variants) | every subgroup class, trivial group included, INFEASIBLE in engine 1, engine 3 CP-SAT and engine 3 SCIP. This control is weak: the linear system alone already fails. | symI_LS6_* |

**Failed controls.** The engines below failed a control and are **not** used for any verdict:
- The column route on the NL_2-type host GF81_C0 (type (2,2,4)): more than 34,545 candidates in one column at 600 s
  (`probe_n9_224`). The control that matches the UNKNOWN L3(3) orientation (an NL_3-type host) is therefore not passed.
- The whole-matrix CP-SAT model: UNKNOWN at 1800 s on n = 9 (`full_n9_224`).

## Target runs (logs)

**Brady host BR68_1, type (4,3,4).**
- Column 0 has exactly 4 candidates: CP-SAT complete, 127 s. SCIP finds the same 4 by no-good counting, 623 s.
- Columns 1 and 77 enumerated directly agree with the candidates transported from column 0.
- MAC: root arc consistency wipes out every domain, giving COMPLETE INFEASIBLE in 0.3 s. The CP-SAT support model is
  INFEASIBLE as well.
- Logs: col_BR68_434_cpsat, col_BR68_434_scipcount, exp*/cmp_BR68_434, mac_BR68_434, sat_BR68_434.

**BR68_1, type (4,4,3).**
- 4 candidates per column: CP-SAT 84 s, SCIP count 4 in 726 s.
- MAC and CP-SAT: COMPLETE INFEASIBLE.
- Logs: col_BR68_443_*, mac_BR68_443, sat_BR68_443.

**Why both orientations fail.** Each column-0 candidate is pairwise compatible with some candidate in only 48 of the
143 other columns. 43 columns are compatible with none of the four (`diag_BR68_434`, `diag_BR68_443`).

**Other runs.**
- BR126_1 column 0: 4 candidates, a consistency check on the isomorphic host (`col_BR126_434_cpsat`).
- Symmetric layer on BR68 (CP-SAT, then SCIP; `s3T_cpsat_BR68`, `s3T_scip_BR68_a`): classes 1-32, 34, 38 and 48
  INFEASIBLE; SCIP agrees on classes 1-17. This layer is superseded by the full-layer verdict above.
- L3(3): `col_L33_probe` gives at least 5,836 candidates, incomplete at 1800 s.
  - Symmetric layer: `symA_L33`, `sym2_test`, `s3T_cpsat_L33*`, `s3T_scip_L33_*`, `e1_L33_b`.
  - Near-miss reports: `nearmiss_L33_*`. There is no case where U is srg and V is not. The best are L3(3)-invariant
    linear solutions, regular with eigenvalues 52, 4^39, +-3.606^32, 0^27, -16^13.
- Trivial group, whole system in engine 1: BR68 UNKNOWN at 1800 s, L3(3) UNKNOWN at 1200 s (`e1triv_*`).
  The BR68 verdict does not depend on this run.

Runtimes are in the logs: the last field of each line, or "wall". The whole lane took about 5.5 CPU hours, one
process at a time.

## How to rerun

- **Software.** Python 3 with numpy and OR-Tools (CP-SAT, plus SCIP through pywraplp), nauty's `dreadnaut` (for
  aut_hosts.py), GAP (l33_build.g and the subgroup scripts), and a C compiler for cand_dfs2.c.
- **Paths.** The scripts were run with the package root at `/scratch/nl344_2026_11_25`. The phase scripts set
  `S=/scratch/nl344_2026_11_25`, and some Python files insert `/scratch/nl344_2026_11_25/code` into sys.path. Either
  place the package there, or replace that string.
- **Build the DFS engine.** `cc -O2 -o code/cand_dfs2 code/cand_dfs2.c`
- **Order of the phase scripts.**
  1. Hosts: `python3 -I code/build_hosts.py <dir holding external/PDS_local> data`, then `code/build_small.py`,
     `code/add_unions.py`, `code/aut_hosts.py` and `code/run_gap.sh code/l33_build.g`.
  2. Controls: `code/phase0.sh`, `phase0b.sh`, `phase_sym0.sh`, `phase_ctrl2.sh`, `phase_ctrl3.sh`.
  3. Symmetric layer: `phase_sub.sh`, `phase_symA.sh`, `phase_sym3*.sh`, `phase_scip2.sh`.
  4. Full layer on BR68: `phase_col2.sh`.
  5. n = 9 column controls and the rest: `phase_rest.sh`, which also runs `phase_n9col.sh` and `phase_triv.sh`.
  6. Planted infeasible controls: `phase_ls6.sh`, `phase_ls6b.sh`.
- **The guard.** Each step runs under `code/guard.sh 5` (wait until the 1-min load is below 5, then nice 19,
  ulimit -v 8 GB). The `*.guard` files in logs/ only record those waits.
- **The Brady verdict alone.** It needs `cand_run.py`, `expand_cand.py`, `csp_mac.py` and `csp_cpsat.py` on
  `data/hosts.npz BR68_1 -12 -4 -3` (and `-4`), with `data/aut.npz`. The exact commands are the lines of
  `phase_col2.sh`. That takes about 10 minutes, plus the SCIP count.

## Files

- code/: every script used, except one unused leftover. The compiled cand_dfs2 binary is not included; build it from
  the .c file.
- logs/: all logs of the lane.
- data/: inputs and outputs.
  - The `HIT_sym_*`, `symhits*`, `m_*_sols`, `f_n4_sols` and `s_*_sol` files are CONTROL splits on 16 and 81 points.
    No 144-point split was ever found.
- SHA256SUMS: a checksum for every file.
