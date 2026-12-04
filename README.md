# ArtinSchelterRegular

Companion code and data for papers on Artin-Schelter regular algebras by Colin Ingalls and coauthors.
The repository is meant to be live: it is updated with new results and new papers.  Each tagged release
is archived on Zenodo, so that papers can cite a fixed version.

**Releases.**
- `v1.0-dim4` (2026-11-30): the version cited by C. Ingalls, *A classification of four-dimensional Koszul Artin–Schelter regular algebras whose Nakayama automorphism has distinct eigenvalues*. It
  contains `classification/` in full; the other folders are placeholders for papers in preparation.
  Zenodo: version DOI [10.5281/zenodo.24792643](https://doi.org/10.5281/zenodo.24792643)
  (all versions: [10.5281/zenodo.24792642](https://doi.org/10.5281/zenodo.24792642)).

## Layout

| folder | contents |
|---|---|
| `classification/` | four-dimensional Koszul AS-regular algebras with twisted superpotentials: strata, families, certificates |
| `quantum-orders/` | quantum orders (with B. Pym) |
| `elliptic/` | the elliptic 2+2 family and Clifford families |
| `nookala/` | K_Q families (with Nookala) |
| `lib/m2`, `lib/magma` | code shared between the projects |
| `site/` | a web page on AS-regular algebras (Markdown, published with GitHub Pages) |

Each paper folder has a README mapping the statements of the paper to the scripts that prove them and the logs
of those runs.

## Software

Macaulay2 (version 1.25 or later) and Magma (V2.25 or later); some scripts need Python 3.
Each script states which system it needs.

## Licences

- Code: MIT License (`LICENSE`).
- Data, results, documentation and the web page: CC BY 4.0 (`LICENSE-data`).

## Citation

See `CITATION.cff`.  Please cite the relevant paper as well as the repository.
