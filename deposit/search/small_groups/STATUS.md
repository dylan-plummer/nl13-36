# (4,4,5) split search, subgroups of order 2 to 31: final status (24 Nov 2026)

`small_subgroups.g` enumerates the subgroup classes with GAP (`ConjugacyClassesSubgroups` of Aut(B)). Each class H
is tested for an LS4(12) graph U, invariant under H, in the complement of B with (B+5I)(U+4I) = 20J and
U^2 = 32I + 4U + 12J.

| host B | order of Aut(B) | classes with 2 <= order of H <= 31 | INFEASIBLE | UNKNOWN |
|---|---|---|---|---|
| X | 190080 | 116 | 76 | 40 |
| Y | 660 | 11 | 5 | 6 |
| Z2 | 120 | 16 | 6 | 10 |
| Z3 | 96 | 56 | 17 | 39 |
| Z4 | 480 | 87 | 45 | 42 |
| total | | 286 | 149 | 137 |

- **INFEASIBLE by order of H:** 4:2, 5:4, 6:2, 8:11, 9:1, 10:12, 11:2, 12:27, 16:32, 18:5, 20:15, 22:1, 24:34, 27:1.
- **UNKNOWN by order of H:** 2:18, 3:6, 4:44, 6:22, 8:37, 9:1, 12:9.
- **Every class of order 16 or more is infeasible.** No subgroup classes have orders 13 to 15. Together with
  `../large_groups` (order >= 32), no colour-preserving subgroup of order >= 13 of Aut(B), for any of the five hosts,
  leaves a (4,4,5) split invariant.
- **No split was found.** The 137 UNKNOWN classes, all of order <= 12, are not exclusions.

**Runs.**
- Round 1: `drive.py`, 120 s per quadratic model.
- Round 2: `drive2.py`, 300 s.
- Round 1 used a copy of Y whose vertex labelling differed from its subgroup generators. Its Y results are discarded,
  and all Y classes come from round 2, which loads Y from the seed construction.
- `final_status.json` gives the outcome per class (`host_index: [order of H, status]`).

**Engine.** `split_orbits.run` in `../../family/`: the linear projection condition first, then the quadratic SRG
condition with product variables, using CP-SAT with 2 workers.
