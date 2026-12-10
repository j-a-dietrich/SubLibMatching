# 🏛️ SubLibMatching

SubLibMatching proposes a paradigm shift in conventional MS² library matching, by analyzing the fragments importance for a library match and suggesting the matched substructure based on the annotated reference spectrum.

---

## ✨ Why use SubLibMatching?

⚡ Fast querying (when reference library pre-computed)

🔭 recover overlooked matches  – less similar spectra might still share the relevant substructure

🔍 Structural insights – you know what substructure is shared between reference and query


## 🚀 Quickstart

### Installation

```bash
conda create -n sublib python=3.11
conda activate sublib
pip install git+https://github.com/j-a-dietrich/SubLibMatching
```

This also installs [MS2X](https://github.com/j-a-dietrich/MS2X) and [NapkinSimilarity](https://github.com/j-a-dietrich/NapkinSimilarity). For development, clone the three repositories and install them editable, the dependencies first:

```bash
pip install -e ./NapkinSimilarity -e ./MS2X
pip install --no-deps -e ./SubLibMatching
```

### Running pipeline

download *WFSR_SubLib.json* from https://zenodo.org/records/24744937

```python
from matchms.importing import load_from_mgf
from SubLibMatching import SubLibMatching

references = list(load_from_mgf("WFSR-LIBRARY.mgf"))  # the library the SubLib was built from
queries = list(load_from_mgf("my_queries.mgf"))

s = SubLibMatching(references)
s.init_ref_library("WFSR_SubLib.json")
predictions = s.predict(queries, threshold=0.5)  # only pairs with NapkinSimilarity score > threshold are kept
```

The output is a pandas DataFrame with one row per (query, reference) pair: `query_idx`, `ref_idx`, `score`, the top `match_mz` fragments, their `match_score`, `certainty_score` and the RDKit `match_substructure` of each top fragment (`None` if the library has none).

#### 🤔 What are these pre-computed substructures?

🛢️ We have precomputed substructures for the WFSR library. This library covers food contaminants
 - Learn something about the WFSR library: https://doi.org/10.1021/acs.analchem.5c03020; 
 - download the WFSR library: https://gnps.ucsd.edu/ProteoSAFe/gnpslibrary.jsp?library=WFSR-LIBRARY
 - download the pre-computed substructures: https://zenodo.org/records/24744937
 
 please cite the Federico et. al. and our publication if you use the combined. <br>

 Pass the path of the json file to `init_ref_library`.
 ❗The pre-computed substructures need to match the reference library. You cannot use the pre-computed substructures with another reference library.

### 🧮 How to use a different reference library

- Of course you do not need to use the WFSR library and our pre-computed substructures:
👉 just calculate the substructures for your own library (see code below)
⏱︎ for the WFSR-Library (6993 spectra), it took us 8:34:05 hours.

```Python
from SubLibMatching import SubLibMatching

s = SubLibMatching([])  # reference spectra are not needed for building
s.create_ref_library(
    input_spectra="../DATASETS/WFSR-LIBRARY.mgf", 
    outfile_name="WFSR_SubLib",
)
```

## 🔮 Future updates

We do not want to make any promises we cannot deliver, but interesting future direction to this project include:
- calculate losses with MS2X 
- create larger library pre-computated library
- make it possible without pre-computing the substructures (long runtimes; however easier to test)


## 📬 Get in Touch

💡 Questions, ideas, or contributions? Open an issue.

---

## 📚 Citation
If you use SubLibMatching in your research, please cite our work:

coming soon