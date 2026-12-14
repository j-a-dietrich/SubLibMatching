import json
import pickle

import numpy as np
import pandas as pd
from matchms.importing import load_from_mgf, load_from_msp
from rdkit import Chem
from tqdm import tqdm

from NapkinSimilarity import prepare_library, prepare_spectrum, score_against_library, score_prepared


def _load_spectra(spectra):
    """Accept a list of matchms spectra or a path to an .mgf/.msp file."""
    if isinstance(spectra, str):
        if spectra.lower().endswith(".mgf"):
            return list(load_from_mgf(spectra))
        if spectra.lower().endswith(".msp"):
            return list(load_from_msp(spectra))
        raise ValueError(f"Data format not supported (use .mgf or .msp): {spectra}")
    return list(spectra)


class SubLibMatching:
    def __init__(self, ref_spectra):
        """
        ref_spectra: the annotated REFERENCE spectra (list of matchms spectra or a
        path to an .mgf/.msp file). Each needs a `spectrum_id` that is a key of the
        substructure library loaded with `init_ref_library`.
        """
        self.ref_spectra = _load_spectra(ref_spectra)
        self._ref_prepared = None

    def init_ref_library(self, library_path):
        if library_path.endswith(".pkl"):
            with open(library_path, "rb") as library:
                self.ref_library = pickle.load(library)

        elif library_path.endswith(".json"):
            self.ref_library = {}

            with open(library_path, "r") as library:
                raw_ref_library = json.load(library)

            for spectrum_id, mz_smiles_pair in raw_ref_library.items():
                self.ref_library[spectrum_id] = {}
                for mz, smiles in mz_smiles_pair.items():
                    if not smiles:
                        self.ref_library[spectrum_id][float(mz)] = None
                    else:
                        substructure = Chem.MolFromSmiles(smiles, sanitize=False)
                        self.ref_library[spectrum_id][float(mz)] = substructure
        else:
            raise ValueError(f"Library format not supported (use .json or .pkl): {library_path}")

        return self

    def create_ref_library(self, input_spectra, outfile_name="SubLib", metakey=None, metavalue=None):
        """
        Annotate every fragment of every reference spectrum with MS2X and save the
        result as `<outfile_name>.json`. Needs ms2x; can take a long time!!!
        """
        from ms2x import MS2X  # only needed for building a library

        spectra = _load_spectra(input_spectra)
        ms2x = MS2X()

        SubLib_json = {}

        for spec in tqdm(spectra):
            if metakey and metavalue and metavalue not in (spec.get(metakey) or ""):
                continue

            smiles = spec.get("smiles")
            spectrum_id = spec.get("spectrum_id")

            if not smiles or not spectrum_id:
                print("invalid spectrum: requires 'spectrum_id' and 'smiles' in metadata")
                continue

            SubLib_json[spectrum_id] = {}
            for mz in spec.peaks.mz:
                substruct, subformula = ms2x.approximate_substructure_by_fragments([mz], smiles)
                if not substruct:
                    SubLib_json[spectrum_id][round(mz, 5)] = None
                else:
                    SubLib_json[spectrum_id][round(mz, 5)] = Chem.MolToSmiles(substruct[0])

        with open(f"{outfile_name}.json", "w") as outfile:
            json.dump(SubLib_json, outfile)
            print(f"{outfile_name}.json saved")

    def predict(self, query_spectra, top_X=3, threshold=0.5, ppm=10, symmetric=False, progress=False):
        """
        Match every query against every reference spectrum.

        Returns a DataFrame with one row per (query, reference) pair with
        score > threshold and at least one shared fragment. `query_idx` and
        `ref_idx` are list positions; `match_substructure` holds RDKit Mols
        (None where the library has no substructure for that fragment).
        """
        query_spectra = _load_spectra(query_spectra)

        # Peaks/losses of the references are extracted and packed once (and kept between calls);
        # each query is then scored against the whole library in one compiled call, and the
        # match details are only computed for the few references above the threshold.
        if self._ref_prepared is None or len(self._ref_prepared) != len(self.ref_spectra):
            self._ref_prepared = [prepare_spectrum(r) for r in self.ref_spectra]
            self._ref_packed = prepare_library(self._ref_prepared)
            self._ref_ids = [r.get("spectrum_id") for r in self.ref_spectra]
        ref_ids = self._ref_ids

        results = []
        iterator = enumerate(query_spectra)
        if progress:
            iterator = tqdm(iterator, total=len(query_spectra))
        for i, q_spec in iterator:
            q_prepared = prepare_spectrum(q_spec)
            scores, _, n_peak_matches = score_against_library(q_prepared, self._ref_packed, ppm)
            for ii in np.flatnonzero((scores > threshold) & (n_peak_matches >= 1)):
                ii = int(ii)
                if symmetric and i == ii:
                    continue
                score, match_mz, match_score, certainty_score = score_prepared(
                    q_prepared, self._ref_prepared[ii], ppm)

                match_score, match_mz = zip(*sorted(zip(match_score, match_mz), reverse=True))

                spectrum_id = ref_ids[ii]
                fragment_library = self.ref_library[spectrum_id]

                substructures = []
                for mz in match_mz[:top_X]:
                    substructures.append(fragment_library.get(round(mz, 5)))

                results.append({
                    "query_idx": i,
                    "ref_idx": ii,
                    "score": score,
                    "match_mz": match_mz[:top_X],
                    "match_score": match_score[:top_X],
                    "certainty_score": certainty_score,
                    "match_substructure": substructures,
                })
        self.results = pd.DataFrame(results)
        return self.results
