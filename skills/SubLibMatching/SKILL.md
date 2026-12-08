---
name: sublibmatching
description: Run SubLibMatching, MS/MS (MS2) library matching that suggests which substructure a query spectrum shares with an annotated reference spectrum. Use for .mgf or .msp spectra when the user wants substructure-level library matches, analogue or partial matches, fragment importance, or to build a substructure library (SubLib JSON), even if they don't name SubLibMatching.
---

# SubLibMatching

Source: https://github.com/j-a-dietrich/SubLibMatching (Apache-2.0). Notes based on commit 8515852.

For each query/reference pair it computes a compression-style similarity, ranks the shared fragments by intensity, and looks up the precomputed substructure of the top fragments. Substructures are approximations (graph search plus BertzCT ranking in MS2X), not confirmed identifications. Say so when reporting them.

## Setup

```bash
git clone https://github.com/j-a-dietrich/SubLibMatching
git clone https://github.com/j-a-dietrich/MS2X
git clone https://github.com/j-a-dietrich/NapKinSimilarity
pip install "matchms>=0.26,<0.34" "rdkit>=2024.3.5,<2025" "numpy>=2" numba find-mfs tqdm pandas
export PYTHONPATH=SubLibMatching:MS2X:NapKinSimilarity:shim
```

The README's clone URLs are malformed (`https://https://`); use the ones above. `PYTHONPATH` replaces the author's hardcoded `sys.path` folders.

## Required shim

`SubLibMatching.py` imports `compression_distance.score_spectra`, which was retrieve from the earlier cloned repository: https://github.com/j-a-dietrich/NapkinSimilarity.

```python
import numpy as np
from NapkinSimilarity.napkin_similarity import run

def score_spectra(query, reference, ppm=10):
    score, mz, weights = run(query, reference, ppm)
    ref_mz = reference.peaks.mz
    # the library is keyed by reference m/z, not the query/reference average
    snapped = [float(ref_mz[np.argmin(np.abs(ref_mz - m))]) for m in mz]
    return float(score), snapped, [float(w) for w in weights], None
```

## Match queries

Reference spectra need `spectrum_id` and `precursor_mz`; queries need `precursor_mz` (for neutral losses).

```python
from matchms.importing import load_from_mgf
from SubLibMatching import SubLibMatching
from rdkit import Chem

refs = list(load_from_mgf("reference.mgf"))   # must be a list
queries = list(load_from_mgf("queries.mgf"))

s = SubLibMatching(refs)                      # REFERENCE spectra, not queries
s.init_ref_library("SubLib.json")
df = s.predict(queries, threshold=0.5, top_X=3, ppm=10)
df["match_substructure"] = df["match_substructure"].map(
    lambda mols: [Chem.MolToSmiles(m) if m else None for m in mols]
) if len(df) else []
df.to_csv("matches.csv", index=False)
```

- Only pairs with `score > threshold` and at least one shared fragment are kept.
- `symmetric=True` skips pairs with equal indices, for matching a list against itself.
- `query_idx` and `ref_idx` are list positions.
- Every matched reference `spectrum_id` must be in the library, or you get `KeyError`.
- The README quickstart passes the query examples as references. Don't copy that unless self-matching is intended.

## Library

For the WFSR food-contaminant library (6993 spectra), the README points to a precomputed `WFSR_SubLib.json` at https://zenodo.org/records/24744937 (link not checked). Get the matching spectra from https://gnps.ucsd.edu/ProteoSAFe/gnpslibrary.jsp?library=WFSR-LIBRARY. A SubLib only works with the library it was built from.

To build your own, each spectrum needs `spectrum_id` and `smiles`. The author reports about 8.5 hours for WFSR, so try a small subset first. Apply this patch, because a peak with no assignable formula otherwise raises `TypeError` and loses the whole run:

```python
from ms2x import MS2X
from SubLibMatching import SubLibMatching

_dfs = MS2X.complete_dfs
MS2X.complete_dfs = lambda self, mol, f: _dfs(self, mol, f) if f else set()

refs_builder = SubLibMatching([])
refs_builder.create_ref_library("reference.mgf", outfile_name="SubLib")
```

The JSON is written only at the end, so split large libraries into chunks and merge the dictionaries. The substructure search has a 0.2 s time limit per fragment, so results can vary between machines.

## Citation

The repo lists its citation as "coming soon". If using the WFSR library, also cite https://doi.org/10.1021/acs.analchem.5c03020.
