# nl13-36

Note, data and programs for

> D. Plummer and A. Kovaľ, *New strongly regular graphs of negative Latin square type NL₁₃(36)*, 2 December 2026. DOI [10.5281/zenodo.24760712](https://doi.org/10.5281/zenodo.24760712).

We construct 38 pairwise non-isomorphic strongly regular graphs with parameters (1296, 481, 172, 182) = NL₁₃(36).
These parameters and those of the complements, (1296, 814, 514, 506), were open in Brouwer's table. The local
ingredient is a spread of twelve 12-cliques in the M₁₂:2 graph srg(144, 66, 30, 30), which refines the rank-4
M₁₂:2 scheme to an amorphic scheme of type (1,1,1,5,5). Any such scheme lifts to 1296 points with the four
directions of AG(2,3).

## Contents

| path | contents |
|---|---|
| `paper/` | `nl13.tex` and the compiled `nl13.pdf` |
| `deposit/` | the joint data deposit, version 0.7: version 0.4 as checked by A. Kovaľ (`srg1296-nl13-deposit-v0.4.tar.gz`, SHA-256 `f9d5ce39…1e0a`) plus his (3,4,4) Brady-host search, his full (4,4,5) search and his verification programs, with our checks; see `deposit/README.md` |

`deposit/` contains:
- the seed construction (`seed/`);
- the 38 graphs and the 121 local graphs in graph6 format, with replay programs (`family/`);
- the independent checks (`audit/`);
- the (4,4,5) split and scheme searches (`search/`);
- A. Kovaľ's verification programs (`verification/`);
- the original working notes (`docs/`).

## Build and check

```
cd paper && pdflatex nl13 && pdflatex nl13
cd deposit && sha256sum -c SHA256SUMS && (cd family && sha256sum -c SHA256SUMS)
cd deposit/seed && python construct.py && python audit.py          # the seed graph: NumPy, then the standard library only
cd deposit/family && python construct_family.py /tmp/nl13-rebuilt   # rebuilds all 159 graph6 files and checks their SHA-256
cd deposit/family && python audit_catalog.py                       # standard library only: every pair of every file
```

Further requirements for the remaining programs are listed in `deposit/README.md`. They are igraph, pynauty, NetworkX,
SciPy, OR-Tools and GAP.

## License

The note, the data and the programs are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
(`LICENSE`, `LICENSE-CC-BY-4.0.txt`).

## Citation

Version 1.0 is archived on Zenodo, DOI [10.5281/zenodo.24760712](https://doi.org/10.5281/zenodo.24760712). The record takes its metadata from
`.zenodo.json`. See also `CITATION.cff`.
