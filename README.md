# 🏛️ SubLibMatching

SubLibMatching proposes a paradigm shift in conventional MS² library matching, by analyzing the fragments importance for a library match and suggesting the matched substructure based on the annotated reference spectrum.

---

## ✨ Why use SubLibMatching?

⚡ Fast querying (when reference library pre-computed)

🔭 recover overlooked matches  – less similar spectra might still share the relevant substructure

🔍 Structural insights – you know what substructure is shared between reference and query


## 🚀 Quickstart

### Installation

Clone the following repositories and install them:

```bash
mkdir SubLibMatchingDirectory
git clone https://https://github.com/j-a-dietrich/MS2X
git clone https://https://github.com/j-a-dietrich/NapKinSimilarity
git clone https://https://github.com/j-a-dietrich/SubLibMatching
cd SubLibMatching
## install dependencies and juypter-notebook (will be updated here soon)
jupyter-notebook
```

### Running pipeline

download *WFSR_SubLib.json* from https://zenodo.org/records/24744937

```python
from matchms.importing import load_from_mgf
from SubLibMatching import SubLibMatching

examples = list(load_from_mgf("examples.mgf"))
s = SubLibMatching(examples)
s.init_ref_library("WFSR_SubLib.json")
predictions = s.predict(examples, threshold=0.0) # if threshold 0.9 then only with compression distance > 0.9 are analyzed for substructure matches
```

output format is a pandas dataframe

#### 🤔 What are these pre-computed substructures?

🛢️ We have precomputed substructures for the WFSR library. This library covers food contaminants
 - Learn something about the WFSR library: https://doi.org/10.1021/acs.analchem.5c03020; 
 - download the WFSR library: https://gnps.ucsd.edu/ProteoSAFe/gnpslibrary.jsp?library=WFSR-LIBRARY
 - download the pre-computed substructures: https://zenodo.org/records/24744937
 
 please cite the Federico et. al. and our publication if you use the combined. <br>

 The json file needs to placed in the same folder as the SubLib.py file.
 ❗The pre-computed substructures need to match the reference library. You cannot use the pre-computed substructures with another reference library.

### 🧮 How to use a different reference library

- Of course you do not need to use the WFSR library and our pre-computed substructures:
👉 just calculate the substructures for your own library (see code below)
⏱︎ for the WFSR-Library (6993 spectra), it took us 8:34:05 hours.

```Python
from matchms.importing import load_from_mgf
from SubLibMatching import SubLibMatching
s = SubLibMatching("../DATASETS/WFSR-LIBRARY.mgf")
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
If you use Spectral Alerts in your research, please cite our work:

coming soon