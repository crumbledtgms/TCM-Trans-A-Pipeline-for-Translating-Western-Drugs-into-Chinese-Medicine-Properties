"""
01_curate_and_verify_smiles.py
Curates and validates canonical parent SMILES, molecular formulas, InChIKeys,
and physicochemical descriptors (Crippen logP, HBD, HBA) via RDKit.
"""
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, MolStandardize


def standardize_parent_smiles(smiles: str):
    mol = Chem.MolFromSmiles(str(smiles).strip())
    if mol is None:
        return None, None, None
    # Strip salts/fragments to retain largest parent component
    lfc = MolStandardize.rdMolStandardize.LargestFragmentChooser()
    parent = lfc.choose(mol)
    can_smi = Chem.MolToSmiles(parent, canonical=True)
    inchikey_14 = Chem.MolToInchiKey(parent)[:14]
    formula = rdMolDescriptors.CalcMolFormula(parent)
    return can_smi, inchikey_14, formula


def compute_physchem(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return {
        "logP": round(Descriptors.MolLogP(mol), 4),
        "HBD": rdMolDescriptors.CalcNumHBD(mol),
        "HBA": rdMolDescriptors.CalcNumHBA(mol),
        "MW": round(Descriptors.MolWt(mol), 2),
    }


if __name__ == "__main__":
    df = pd.read_excel(
        "paper5_supplementary_v4.xlsx",
        sheet_name="S2_150_Drugs_Profiling",
        skiprows=3,
    ).iloc[:150]

    records = []
    for _, row in df.iterrows():
        can_smi, ik14, form = standardize_parent_smiles(row["Canonical SMILES"])
        props = compute_physchem(can_smi)
        records.append({
            "Global_ID": row["Global ID"],
            "Therapeutic_Class": row["Therapeutic Class"],
            "Drug_Name": row["Drug Name"],
            "Canonical_Parent_SMILES": can_smi,
            "InChIKey_14": ik14,
            "Formula": form,
            **props,
        })

    out_df = pd.DataFrame(records)
    out_df.to_csv("verified_150_drugs_rdkit.csv", index=False)
    print(
        f"Verified {len(out_df)} drugs successfully. "
        f"Invalid SMILES: {out_df['Canonical_Parent_SMILES'].isna().sum()}"
    )
