"""Live PubChem SMILES verification, RDKit proxy Pfizer 6-component CNS MPO audit,
PAINS/Brenk medicinal-chemistry alert screening, and 6 zero-PAINS/zero-Brenk 2D ligand-based
medicinal-chemistry hypotheses (ALS-OX-1..3 and ALS-GLU-1..3) contextualized against
clinical ALS PK / ADORE (PMID:43051186) outcomes.

Exports:
  - als_cns_chemistry.csv
"""

from __future__ import annotations

import csv
import json
import math
import urllib.parse
from pathlib import Path
from typing import Dict, List, Tuple

import requests
from rdkit import Chem
from rdkit.Chem import Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pubchem"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

CLINICAL_COMPOUNDS = [
    ("Edaravone",            "CID 4021",      4021,      "Approved_IV_Oral_Failed_ADORE_Ph3",
     "Pyrazolone radical scavenger; FDA-approved IV/oral suspension (RADICAVA ORS: 105 mg oral susp, 57% F, 4.5-9 h t1/2, Phase II UGT/sulfate conjugation); distinct continuous daily solid oral formulation FNP122 (100 mg/day) did not slow ALSFRS-R decline in Phase 3 ADORE (PMID:43051186; <=24 mo onset, VC>=70%, 0.35-1.50 pts/mo)"),
    ("Riluzole",             "CID 5070",      5070,      "Approved_Oral_ALS_SoC",
     "Benzothiazole glutamatergic/Na+-channel modulator; oral ALS standard of care; predominantly metabolized by hepatic CYP1A2 and glucuronidation"),
    ("Troriluzole",          "CID 121488186", 121488186, "Clinical_Prodrug_Riluzole",
     "Tripeptide prodrug of riluzole designed to bypass hepatic first-pass CYP1A2 variability and improve oral PK consistency"),
    ("Ebselen",              "CID 3194",      3194,      "Preclinical_Clinical_SOD1_Cys111",
     "Organoselenium covalent SOD1 Cys111 dimer stabilizer (PDB 5O40/6Z4G) and glutathione peroxidase mimetic"),
    ("Masitinib",            "CID 10074640",  10074640,  "Investigational_Ph3_ALS_TKI",
     "Oral CSF1R/c-Kit/Lyn tyrosine kinase inhibitor evaluated in ALS Phase 2/3 (AB10015/AB19001)"),
    ("Taurursodiol (TUDCA)", "CID 9848818",   9848818,   "Withdrawn_AMX0035_Component",
     "Hydrophilic bile acid component of AMX0035 (withdrawn after negative Phase 3 PHOENIX trial); poor passive BBB score"),
    ("4-Phenylbutyric acid", "CID 4775",      4775,      "Withdrawn_AMX0035_ParentAcid",
     "Parent free acid of sodium phenylbutyrate (HDACi/chemical chaperone component of AMX0035)"),
    ("Pridopidine",          "CID 9795739",   9795739,   "Investigational_ALS_S1R_Agonist",
     "Oral sigma-1 receptor (S1R) agonist evaluated in HEALEY ALS Platform Trial (Regimen D)"),
]

# 6 untested 2D ligand-based medicinal-chemistry hypotheses (strictly zero-PAINS, zero-Brenk)
# ALS-OX-1..3: Non-Brenk fluorinated chromane / hydroxypyridine / dihydrobenzofuran-inspired
#              metabolic-soft-spot-modulated oxidative-stress/NRF2-compatible CNS scaffolds
# ALS-GLU-1..3: Riluzole benzothiazole CYP1A2-soft-spot-blocked & polarity-tuned 2D hypotheses
HYPOTHESIS_COMPOUNDS = [
    ("ALS-OX-1",  "Untested_2D_Hypothesis", None, "2D_Hypothesis_Oxidative_Axis",
     "7-Fluoro-6-hydroxy-N,N-dimethylchromane-2-carboxamide (2D ligand-based hypothesis): ortho-F-flanked chromanol entering Pfizer TPSA 40-90 Å² zone; caveats: racemic C2 stereocenter and retained free phenol UGT/SULT conjugation handle"),
    ("ALS-OX-2",  "Untested_2D_Hypothesis", None, "2D_Hypothesis_Oxidative_Axis",
     "2-(Morpholinomethyl)-5-(trifluoromethyl)pyridin-3-ol (2D ligand-based hypothesis): non-pyrazolone CF3-substituted 3-hydroxypyridine core; caveat: retains free 3-hydroxypyridine UGT/SULT conjugation handle"),
    ("ALS-OX-3",  "Untested_2D_Hypothesis", None, "2D_Hypothesis_Oxidative_Axis",
     "N-Methyl-3-(3,4-difluorophenyl)-1H-pyrazole-5-carboxamide (2D ligand-based hypothesis): difluorophenyl-pyrazole-carboxamide non-enolic scaffold; caveat: lacks a phenol/enol radical-scavenging H-atom-transfer motif"),
    ("ALS-GLU-1", "Untested_2D_Hypothesis", None, "2D_Hypothesis_Riluzole_CYP1A2",
     "5-Fluoro-6-(trifluoromethoxy)-1,3-benzothiazol-2-amine (2D ligand-based hypothesis): ortho-F flanking aryl ring; caveat: retains exocyclic 2-amino (-NH2) primary site of human CYP1A2 N-hydroxylation"),
    ("ALS-GLU-2", "Untested_2D_Hypothesis", None, "2D_Hypothesis_Riluzole_CYP1A2",
     "6-(Difluoromethoxy)-5-fluoro-1,3-benzothiazol-2-amine (2D ligand-based hypothesis): CHF2O + ortho-F tuning lipophilicity; caveat: retains exocyclic 2-amino (-NH2) primary site of human CYP1A2 N-hydroxylation"),
    ("ALS-GLU-3", "Untested_2D_Hypothesis", None, "2D_Hypothesis_Riluzole_CYP1A2",
     "6-(Trifluoromethoxy)-[1,3]thiazolo[4,5-b]pyridin-2-amine (2D ligand-based hypothesis): 4-aza-benzothiazole lowering cLogP and raising TPSA; caveat: retains exocyclic 2-amino (-NH2) primary site of human CYP1A2 N-hydroxylation"),
]

HYPOTHESIS_SMILES = {
    "ALS-OX-1":  "CN(C)C(=O)C1CCc2cc(O)c(F)cc2O1",
    "ALS-OX-2":  "Oc1cc(C(F)(F)F)cnc1CN1CCOCC1",
    "ALS-OX-3":  "CNC(=O)c1cc(-c2ccc(F)c(F)c2)[nH]n1",
    "ALS-GLU-1": "Nc1nc2cc(F)c(OC(F)(F)F)cc2s1",
    "ALS-GLU-2": "Nc1nc2cc(F)c(OC(F)F)cc2s1",
    "ALS-GLU-3": "Nc1nc2ncc(OC(F)(F)F)cc2s1",
}


def fetch_pubchem_smiles(cid: int) -> Tuple[str, str]:
    fp = CACHE_DIR / f"cid_{cid}.json"
    if fp.exists():
        d = json.loads(fp.read_text(encoding="utf-8"))
        return d["smiles"], d["inchikey"]
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES,CanonicalSMILES,SMILES,InChIKey/JSON"
    r = requests.get(url, timeout=25)
    r.raise_for_status()
    props = r.json()["PropertyTable"]["Properties"][0]
    smi = props.get("IsomericSMILES") or props.get("SMILES") or props.get("CanonicalSMILES")
    ik = props.get("InChIKey", "")
    fp.write_text(json.dumps({"cid": cid, "smiles": smi, "inchikey": ik}, indent=2), encoding="utf-8")
    return smi, ik


def estimate_basic_pka_proxy(mol: Chem.Mol) -> Tuple[float, str]:
    """Documented SMARTS-tier basic pKa* proxy (NOT quantum/experimental pKa)."""
    # Strong aliphatic tertiary/secondary/primary amines
    pat_guanidine = Chem.MolFromSmarts("[NX3][CX3](=[NX2])[NX3]")
    pat_aliph_amine = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*)]")
    pat_aniline_amidine = Chem.MolFromSmarts("[NX3;H2,H1]c1nc2ccccc2s1")
    pat_pyridine = Chem.MolFromSmarts("[nX2]1ccccc1")
    pat_acid = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
    pat_sulfonic = Chem.MolFromSmarts("S(=O)(=O)[OX2H1]")

    if mol.HasSubstructMatch(pat_guanidine):
        return 11.5, "SMARTS_guanidine"
    if mol.HasSubstructMatch(pat_aliph_amine):
        # Morpholine / piperazine / piperidine / aliphatic amine
        if mol.HasSubstructMatch(Chem.MolFromSmarts("N1CCOCC1")):
            return 7.0, "SMARTS_morpholine"
        if mol.HasSubstructMatch(Chem.MolFromSmarts("N1CCNCC1")) or mol.HasSubstructMatch(Chem.MolFromSmarts("N1CCN(C)CC1")):
            return 8.5, "SMARTS_piperazine"
        if mol.HasSubstructMatch(Chem.MolFromSmarts("N1CCCCC1")):
            return 9.2, "SMARTS_piperidine"
        return 9.0, "SMARTS_aliphatic_amine"
    if mol.HasSubstructMatch(pat_aniline_amidine):
        return 4.6, "SMARTS_2_aminobenzothiazole"
    if mol.HasSubstructMatch(pat_pyridine):
        return 5.2, "SMARTS_pyridine"
    if mol.HasSubstructMatch(pat_sulfonic):
        return 1.5, "SMARTS_sulfonic_acid_neutral_base"
    if mol.HasSubstructMatch(pat_acid):
        return 2.0, "SMARTS_carboxylic_acid_neutral_base"
    return 4.0, "SMARTS_neutral_or_weak_base"


def estimate_clogd74_proxy(mol: Chem.Mol, clogp: float, pka_base: float) -> float:
    """Documented Henderson-Hasselbalch SMARTS-tier cLogD7.4* proxy from Crippen cLogP."""
    pat_sulfonic = Chem.MolFromSmarts("S(=O)(=O)[OX2H1]")
    pat_acid = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
    if mol.HasSubstructMatch(pat_sulfonic):
        # Sulfonic acid pKa ~ 1.5 -> predominantly anionic at pH 7.4 (approx -3.0 logD shift)
        return clogp - 3.0
    if mol.HasSubstructMatch(pat_acid):
        # Carboxylic acid pKa ~ 4.7 -> anionic at pH 7.4
        return clogp - math.log10(1.0 + 10.0 ** (7.4 - 4.7))
    if pka_base > 7.4:
        return clogp - math.log10(1.0 + 10.0 ** (pka_base - 7.4))
    return clogp


def pfizer_mpo_components(mw: float, clogp: float, clogd: float, tpsa: float, hbd: int, pka: float) -> Dict[str, float]:
    """Exact Pfizer Wager et al. (2010/2016) 6-component CNS MPO monotonic/hump desirability functions (each 0-1)."""
    def lin_desc(x, lo, hi):
        if x <= lo:
            return 1.0
        if x >= hi:
            return 0.0
        return (hi - x) / (hi - lo)

    def tpsa_hump(x):
        if x <= 20.0 or x >= 120.0:
            return 0.0
        if 40.0 <= x <= 90.0:
            return 1.0
        if 20.0 < x < 40.0:
            return (x - 20.0) / 20.0
        return (120.0 - x) / 30.0

    # Exact Wager et al. (2010) Table 1 HBD breakpoints: T0 = 0.5, T1 = 3.5
    c_mw = lin_desc(mw, 360.0, 500.0)
    c_logp = lin_desc(clogp, 3.0, 5.0)
    c_logd = lin_desc(clogd, 2.0, 4.0)
    c_tpsa = tpsa_hump(tpsa)
    c_hbd = lin_desc(float(hbd), 0.5, 3.5)
    c_pka = lin_desc(pka, 8.0, 10.0)
    total = c_mw + c_logp + c_logd + c_tpsa + c_hbd + c_pka
    return {
        "mpo_mw": c_mw,
        "mpo_clogp": c_logp,
        "mpo_clogd": c_logd,
        "mpo_tpsa": c_tpsa,
        "mpo_hbd": c_hbd,
        "mpo_pka": c_pka,
        "proxy_cns_mpo": total,
    }


def main():
    print("=== Module 4: ALS Small-Molecule RDKit Proxy CNS MPO & 2D Medicinal-Chemistry Audit ===")
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    rows = []

    all_items = []
    for name, cid_str, cid_int, status, note in CLINICAL_COMPOUNDS:
        smi, ik = fetch_pubchem_smiles(cid_int)
        all_items.append((name, cid_str, smi, ik, status, "Clinical_Benchmark", note))
    for name, cid_str, _, status, note in HYPOTHESIS_COMPOUNDS:
        smi = HYPOTHESIS_SMILES[name]
        mol_tmp = Chem.MolFromSmiles(smi)
        assert mol_tmp is not None, f"Invalid SMILES for {name}: {smi}"
        can_smi = Chem.MolToSmiles(mol_tmp, isomericSmiles=True)
        ik = Chem.MolToInchiKey(mol_tmp)
        all_items.append((name, cid_str, can_smi, ik, status, "Untested_2D_Hypothesis", note))

    for name, cid_str, smi, ik, status, category, note in all_items:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Failed to parse SMILES for {name}: {smi}"
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        mw = float(Descriptors.MolWt(mol))
        clogp = float(Descriptors.MolLogP(mol))
        tpsa = float(Descriptors.TPSA(mol))
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(Lipinski.NumRotatableBonds(mol))
        fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
        qed_val = float(QED.qed(mol))
        pka_val, pka_rule = estimate_basic_pka_proxy(mol)
        clogd_val = estimate_clogd74_proxy(mol, clogp, pka_val)
        mpo = pfizer_mpo_components(mw, clogp, clogd_val, tpsa, hbd, pka_val)

        pains_matches = [e.GetDescription() for e in pains_cat.GetMatches(mol)]
        brenk_matches = [e.GetDescription() for e in brenk_cat.GetMatches(mol)]

        if category == "Untested_2D_Hypothesis":
            assert len(pains_matches) == 0, f"Hypothesis {name} triggered PAINS: {pains_matches}"
            assert len(brenk_matches) == 0, f"Hypothesis {name} triggered Brenk: {brenk_matches}"

        rows.append({
            "compound": name,
            "pubchem_cid": cid_str,
            "category": category,
            "clinical_status": status,
            "canonical_isomeric_smiles": can_smi,
            "inchikey": ik,
            "MW": f"{mw:.2f}",
            "Crippen_cLogP": f"{clogp:.2f}",
            "proxy_cLogD74_star": f"{clogd_val:.2f}",
            "TPSA_A2": f"{tpsa:.2f}",
            "HBD": hbd,
            "HBA": hba,
            "RotB": rotb,
            "Fsp3": f"{fsp3:.2f}",
            "proxy_pKa_star": f"{pka_val:.2f}",
            "pKa_proxy_rule": pka_rule,
            "QED": f"{qed_val:.3f}",
            "mpo_mw": f"{mpo['mpo_mw']:.3f}",
            "mpo_clogp": f"{mpo['mpo_clogp']:.3f}",
            "mpo_clogd": f"{mpo['mpo_clogd']:.3f}",
            "mpo_tpsa": f"{mpo['mpo_tpsa']:.3f}",
            "mpo_hbd": f"{mpo['mpo_hbd']:.3f}",
            "mpo_pka": f"{mpo['mpo_pka']:.3f}",
            "proxy_CNS_MPO": f"{mpo['proxy_cns_mpo']:.2f}",
            "PAINS_count": len(pains_matches),
            "PAINS_alerts": "; ".join(pains_matches) if pains_matches else "None",
            "Brenk_count": len(brenk_matches),
            "Brenk_alerts": "; ".join(brenk_matches) if brenk_matches else "None",
            "notes": note,
        })
        print(
            f"  {name:22s} | MW={mw:6.1f} | cLogP={clogp:5.2f} | cLogD*={clogd_val:5.2f} | "
            f"TPSA={tpsa:6.2f} | HBD={hbd} | QED={qed_val:.3f} | MPO={mpo['proxy_cns_mpo']:.2f} | "
            f"PAINS={len(pains_matches)} | Brenk={len(brenk_matches)} ({'; '.join(brenk_matches) if brenk_matches else 'None'})"
        )

    out_fp = BASE_DIR / "als_cns_chemistry.csv"
    with out_fp.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"  Wrote {out_fp.name} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
