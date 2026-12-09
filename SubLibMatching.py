import json
import pickle
import pandas as pd

from tqdm import tqdm
from rdkit import Chem

from matchms.importing import load_from_mgf, load_from_msp

import sys
sys.path.append("../WP4A_MS2X/")
sys.path.append("../WP4B_NapkinSim/")
from ms2x import MS2X
from Napkin_Similarity.compression_distance import score_spectra
#from napkin_similarity import run_with_certainty as density_score



class SubLibMatching:
    def __init__(self, ref_spectra):
        self.ref_spectra = ref_spectra # same number of significant digits compared to ref_lib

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
        
        return self


    def create_ref_library(self, input_spectra, outfile_name="SubLib", metakey=None, metavalue=None):
        """
        needs ms2x; can take a long time!!!
        """
        if type(input_spectra) == list:
            spectra = input_spectra
        elif input_spectra.endswith(".mgf"):
            spectra = load_from_mgf(input_spectra)
        elif input_spectra.endswith(".msp"):
            spectra = load_from_msp(input_spectra)
        else:
            print("data format not supported.")

        ms2x = MS2X()

        SubLib_json = {}
        SubLib_pkl = {}
        
        for spec in tqdm(spectra):

            if not metavalue or not metakey:
                ("No selection through metakeys and metavalues")
                pass

            elif not metavalue in spec.get(metakey):
                continue

            smiles = spec.get("smiles")
            spectrum_id = spec.get("spectrum_id")

            if not smiles or not spectrum_id:
                print("invalid spectrum: requires 'spectrum_id' and 'smiles' in metadata")
                continue

            SubLib_pkl[spectrum_id] = {}
            SubLib_json[spectrum_id] = {}
            for mz in spec.peaks.mz:
                substruct, subformula = ms2x.approximate_substructure_by_fragments([mz], smiles)
                if not substruct:
                    SubLib_json[spectrum_id][round(mz,5)] = None
                    SubLib_pkl[spectrum_id][round(mz,5)] = None
                else:
                    subsmiles = Chem.MolToSmiles(substruct[0])
                    SubLib_pkl[spectrum_id][round(mz,5)] = substruct[0]
                    SubLib_json[spectrum_id][round(mz,5)] = subsmiles

        #with open(f"{outfile_name}.pkl", "wb") as outfile:
        #    pickle.dump(SubLib_pkl, outfile)
        #    print(f"{outfile_name}.pkl saved")

        with open(f"{outfile_name}.json", "w") as outfile:
            json.dump(SubLib_json, outfile)
            print(f"{outfile_name}.json saved")
            

    def predict(self, query_spectra, top_X=3, threshold=0.5, ppm=10, symmetric=False):
        if type(query_spectra) == list:
            query_spectra = query_spectra
        elif query_spectra.endswith(".mgf"):
            query_spectra = load_from_mgf(query_spectra)
        elif query_spectra.endswith(".msp"):
            query_spectra = load_from_msp(query_spectra)
        else:
            print("data format not supported.")


        results = []
        for i, q_spec in enumerate(query_spectra): # add tqdm
            for ii, r_spec in enumerate(self.ref_spectra):
                if symmetric and i == ii:
                    continue
                score, match_mz, match_score, certainty_score = score_spectra(q_spec, r_spec, ppm)

                if score <= threshold or len(match_score) < 1:
                    continue

                match_score, match_mz = zip(*sorted(zip(match_score, match_mz), reverse=True))

                spectrum_id = r_spec.get("spectrum_id")

                substructures = []
                for mz in match_mz[:top_X]:
                    if not round(mz, 5) in self.ref_library[spectrum_id]:
                        #print(f"{round(mz, 5)} for spec {spectrum_id} not in SubLib")
                        substructures.append(None)
                    else:
                        substructure = self.ref_library[spectrum_id][round(mz, 5)]
                        substructures.append(substructure)
                results.append({
                    "query_idx": i,
                    "ref_idx": ii,
                    "score": score,
                    "match_mz": match_mz[:top_X],
                    "match_score": match_score[:top_X],
                    "certainty_score": certainty_score,
                    "match_substructure": substructures
                })
        self.results = pd.DataFrame(results)
        return self.results