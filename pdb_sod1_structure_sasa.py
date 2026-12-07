"""Live RCSB PDB 160-point Shrake–Rupley SASA structural ablation, binder pre-organization audit,
homodimer/amyloid-fibril interface Jaccard comparison, Open Targets SOD1–ALS query, and live
ClinVar ALS-associated SOD1 variant contact/escape audit extending the published Sept 10, 2026
Communications Chemistry study (DOI: 10.1038/s42004-026-02200-6; Takahashi, Muraki, Sue, Kubo,
Kambe, & Furukawa, Keio University; PDB 23WU, 23WS, 23WT released Sept 30, 2026).

Exports:
  - sod1_pdb_interface_sasa.csv
  - sod1_complex_comparison.csv
  - sod1_variant_contact_audit.csv
"""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import requests
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

N_SPHERE_POINTS = 160
CONTACT_CUTOFF_A = 4.0
POLAR_CUTOFF_A = 3.5
SALT_CUTOFF_A = 4.0
BSA_CONTACT_THRESH = 1.0  # Å² minimum BSA to define an interface residue

# Curated 13 live-verified human SOD1 / de novo binder structures
PDB_CATALOG = [
    ("23WU", "Monomeric SOD1 (7-mut apo/SS-free) + de novo binder #313-604"),
    ("23WS", "Apo de novo SOD1 parent binder #313"),
    ("23WT", "Apo de novo non-binder design #13136 (same dimer interface; BLI-negative)"),
    ("9XJ0", "WT Cu,Zn-SOD1 homodimer (2026 serial synchrotron crystallography)"),
    ("2C9V", "WT Cu,Zn-SOD1 homodimer (1.07 Å atomic resolution)"),
    ("1UXM", "ALS mutant A4V Cu,Zn-SOD1 homodimer"),
    ("2WKO", "ALS mutant G93A Cu,Zn-SOD1 homodimer"),
    ("1OZT", "ALS mutant apo-H46R SOD1 homodimer"),
    ("5O40", "WT SOD1 covalently bound to ebselen (9JT) at Cys111"),
    ("6Z4G", "ALS mutant A4V SOD1 covalently bound to ebselen (9JT) at Cys111"),
    ("8CCX", "WT SOD1 covalently cross-linked by S-XL6 (UDI) across Cys111"),
    ("7VZF", "Full-length human SOD1 amyloid fibril cryo-EM"),
    ("8IHV", "ALS mutant H46R human SOD1 amyloid fibril cryo-EM"),
]

# 11 major ClinVar-annotated ALS-associated SOD1 missense variants (mature SOD1 numbering 1..153;
# HGVS NP_000445.1 protein position = mature_pos + 1 due to N-terminal initiator Met cleavage;
# exact ClinVar germline classifications queried live: 7 Pathogenic, 2 Pathogenic/Likely pathogenic,
# 1 Likely pathogenic [V148I], 1 Conflicting classifications [D90A])
ALS_VARIANTS = [
    ("A4V",   4,   "Ala", "Val", "p.Ala5Val",   "Most common North American fALS mutation; severe dimer destabilization, rapid progression (~1-2 yr survival)"),
    ("G37R",  37,  "Gly", "Arg", "p.Gly38Arg",  "Classic fALS beta-plug/loop III mutation; slower progression; well-characterized murine model"),
    ("H46R",  46,  "His", "Arg", "p.His47Arg",  "Copper-coordinating active-site mutation; dominant Japanese fALS; prolonged progression (~17 yr)"),
    ("G85R",  85,  "Gly", "Arg", "p.Gly86Arg",  "Metal-deficient misfolding-prone fALS mutant near Zn loop IV"),
    ("D90A",  90,  "Asp", "Ala", "p.Asp91Ala",  "Most common European/Scandinavian ALS SOD1 variant (typically recessive in Scandinavia, dominant elsewhere)"),
    ("G93A",  93,  "Gly", "Ala", "p.Gly94Ala",  "Canonical beta-barrel turn fALS mutation (preclinical B6SJL-Tg(SOD1*G93A) benchmark)"),
    ("E100G", 100, "Glu", "Gly", "p.Glu101Gly", "Surface beta6 strand fALS mutation altering electrostatic stability"),
    ("I113T", 113, "Ile", "Thr", "p.Ile114Thr", "Common UK/European dimer-interface fALS mutation with incomplete penetrance"),
    ("L144F", 144, "Leu", "Phe", "p.Leu145Phe", "C-terminal beta8-adjacent fALS mutation; relatively slow progression"),
    ("V148G", 148, "Val", "Gly", "p.Val149Gly", "Hydrophobic dimer-interface beta8 core fALS mutation; severe destabilization"),
    ("V148I", 148, "Val", "Ile", "p.Val149Ile", "Hydrophobic dimer-interface beta8 core fALS mutation"),
]

# Engineered substitutions in 23WU monomeric SOD1 construct (entity 1)
CONSTRUCT_MUTS_23WU = {
    6: "C6S",
    57: "C57S",
    63: "H63A",
    80: "H80A",
    83: "D83A",
    111: "C111S",
    146: "C146S",
}

ACIDIC_ATOMS = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
BASIC_ATOMS = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE")}


def download_cif(pdb_id: str) -> Path:
    fp = CACHE_DIR / f"{pdb_id}.cif"
    if not fp.exists():
        r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=60)
        r.raise_for_status()
        fp.write_bytes(r.content)
    return fp


def fetch_rcsb_meta(pdb_id: str) -> dict:
    meta_fp = CACHE_DIR / f"{pdb_id}_meta.json"
    if meta_fp.exists():
        cached = json.loads(meta_fp.read_text(encoding="utf-8"))
        if "doi" in cached and "r_work" in cached:
            return cached
    r = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", timeout=30)
    r.raise_for_status()
    j = r.json()
    cit = j.get("rcsb_primary_citation", {})
    res_list = j.get("rcsb_entry_info", {}).get("resolution_combined") or []
    ref = (j.get("refine") or [{}])[0]
    out = {
        "pdb_id": pdb_id,
        "title": j.get("struct", {}).get("title", ""),
        "release_date": (j.get("rcsb_accession_info", {}).get("initial_release_date") or "")[:10],
        "resolution_A": float(res_list[0]) if res_list else None,
        "method": (j.get("exptl") or [{}])[0].get("method", ""),
        "pmid": cit.get("pdbx_database_id_PubMed"),
        "doi": cit.get("pdbx_database_id_DOI"),
        "r_work": ref.get("ls_R_factor_R_work"),
        "r_free": ref.get("ls_R_factor_R_free"),
        "solvent_atoms": j.get("rcsb_entry_info", {}).get("deposited_solvent_atom_count"),
        "authors": ", ".join((cit.get("rcsb_authors") or [])[:4]),
    }
    meta_fp.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def fetch_opentargets_sod1() -> dict:
    ot_fp = CACHE_DIR / "opentargets_sod1.json"
    if ot_fp.exists():
        return json.loads(ot_fp.read_text(encoding="utf-8"))
    q = """
    query {
      target(ensemblId: "ENSG00000142168") {
        id
        approvedSymbol
        approvedName
        tractability { label modality value }
        geneticConstraint { constraintType exp obs oe oeLower oeUpper score }
        associatedDiseases(page: {index: 0, size: 10}) {
          count
          rows {
            disease { id name }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    r = requests.post("https://api.platform.opentargets.org/api/v4/graphql", json={"query": q}, timeout=30)
    r.raise_for_status()
    data = r.json()["data"]["target"]
    ot_fp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def fetch_clinvar_sod1_variants() -> Dict[str, dict]:
    cv_fp = CACHE_DIR / "clinvar_sod1_variants.json"
    if cv_fp.exists():
        return json.loads(cv_fp.read_text(encoding="utf-8"))
    out: Dict[str, dict] = {}
    for label, mpos, wt3, mut3, hgvs_p, _ in ALS_VARIANTS:
        term = f'SOD1[gene] AND ("{hgvs_p}"[tiab] OR "{hgvs_p}"[all] OR "{label}"[all])'
        r = requests.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "clinvar", "term": term, "retmax": 10, "retmode": "json"},
            timeout=25,
        )
        time.sleep(0.42)
        ids = r.json().get("esearchresult", {}).get("idlist", [])
        chosen = None
        if ids:
            es = requests.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "clinvar", "id": ",".join(ids), "retmode": "json"},
                timeout=25,
            )
            time.sleep(0.42)
            res = es.json().get("result", {})
            # Prefer exact NP_000445.1 / NM_000454.5 match with germline classification
            for vid in ids:
                rec = res.get(vid, {})
                title = rec.get("title", "")
                if f"({hgvs_p})" in title and "NM_000454" in title:
                    chosen = rec
                    chosen["_vid"] = vid
                    break
            if chosen is None:
                for vid in ids:
                    rec = res.get(vid, {})
                    if f"({hgvs_p})" in rec.get("title", ""):
                        chosen = rec
                        chosen["_vid"] = vid
                        break
            if chosen is None:
                chosen = res.get(ids[0], {})
                chosen["_vid"] = ids[0]
        if chosen:
            gc = chosen.get("germline_classification") or {}
            clinsig = gc.get("description") or chosen.get("clinical_significance", {}).get("description", "")
            revstat = gc.get("review_status") or chosen.get("clinical_significance", {}).get("review_status", "")
            out[label] = {
                "clinvar_variation_id": str(chosen.get("_vid", "")),
                "clinvar_accession": str(chosen.get("accession", "")),
                "clinvar_title": str(chosen.get("title", "")),
                "clinvar_significance": str(clinsig),
                "clinvar_review_status": str(revstat),
            }
        else:
            out[label] = {
                "clinvar_variation_id": "NOT_FOUND",
                "clinvar_accession": "",
                "clinvar_title": "",
                "clinvar_significance": "",
                "clinvar_review_status": "",
            }
    cv_fp.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def get_std_residues(chain, min_res: Optional[int] = None, max_res: Optional[int] = None):
    res_list = []
    for r in chain:
        if r.id[0] != " ":
            continue
        rn = r.id[1]
        if min_res is not None and rn < min_res:
            continue
        if max_res is not None and rn > max_res:
            continue
        res_list.append(r)
    return res_list


def heavy_atoms(residue):
    return [a for a in residue.get_atoms() if (a.element or "").upper() != "H"]


def build_subset_structure(pdb_id: str, chain_res_map: Dict[str, List]):
    """Build a fresh Bio.PDB Structure containing selected chains/residues (heavy atoms only) for exact SASA."""
    from Bio.PDB.Structure import Structure
    from Bio.PDB.Model import Model
    from Bio.PDB.Chain import Chain

    st = Structure(pdb_id)
    mod = Model(0)
    st.add(mod)
    for cid, residues in chain_res_map.items():
        ch = Chain(cid)
        for r in residues:
            r_copy = r.copy()
            # strip hydrogens and disordered altloc duplicates cleanly
            for atom_id in list(r_copy.child_dict.keys()):
                a = r_copy[atom_id]
                if (a.element or "").upper() == "H":
                    r_copy.detach_child(atom_id)
            ch.add(r_copy)
        mod.add(ch)
    return st


def compute_sasa_per_residue(pdb_id: str, chain_res_map: Dict[str, List]) -> Dict[Tuple[str, int], float]:
    st = build_subset_structure(pdb_id, chain_res_map)
    sr = ShrakeRupley(n_points=N_SPHERE_POINTS)
    sr.compute(st, level="R")
    out: Dict[Tuple[str, int], float] = {}
    mod = next(st.get_models())
    for ch in mod:
        for r in ch:
            out[(ch.id, r.id[1])] = float(getattr(r, "sasa", 0.0))
    return out


def analyze_protein_interface(
    pdb_id: str,
    model,
    target_chain_id: str,
    partner_chain_ids: List[str],
    target_min_res: Optional[int] = 1,
    target_max_res: Optional[int] = 153,
    include_partner_het: Optional[Set[str]] = None,
) -> Tuple[List[dict], dict]:
    """Direct 160-point Shrake–Rupley SASA & coordinate contact audit for target_chain vs partner_chains."""
    t_res = get_std_residues(model[target_chain_id], target_min_res, target_max_res)
    p_map: Dict[str, List] = {}
    for pid in partner_chain_ids:
        res_p = get_std_residues(model[pid])
        if include_partner_het:
            for r in model[pid]:
                if r.id[0] != " " and r.resname in include_partner_het:
                    res_p.append(r)
        p_map[pid] = res_p

    sasa_free_t = compute_sasa_per_residue(pdb_id, {target_chain_id: t_res})
    sasa_free_p = compute_sasa_per_residue(pdb_id, p_map)
    both_map = {target_chain_id: t_res}
    both_map.update(p_map)
    sasa_complex = compute_sasa_per_residue(pdb_id, both_map)

    # Pre-extract partner atoms for distance contacts
    partner_atoms = []
    for pid, res_list in p_map.items():
        for pr in res_list:
            for pa in heavy_atoms(pr):
                partner_atoms.append((pid, pr.id[1], pr.resname, pa.get_name(), (pa.element or "").upper(), pa.coord))
    p_coords = np.array([x[5] for x in partner_atoms]) if partner_atoms else np.zeros((0, 3))

    rows = []
    tot_bsa_target = 0.0
    tot_polar_pairs = 0
    tot_salt_pairs = 0
    tot_heavy_pairs = 0

    for tr in t_res:
        rn = tr.id[1]
        rname = tr.resname
        s_free = sasa_free_t.get((target_chain_id, rn), 0.0)
        s_comp = sasa_complex.get((target_chain_id, rn), 0.0)
        bsa = max(0.0, s_free - s_comp)
        tot_bsa_target += bsa

        t_atoms = heavy_atoms(tr)
        if not t_atoms or len(partner_atoms) == 0:
            min_d = float("inf")
            nearest_partner = ""
            n_heavy = 0
            n_polar = 0
            n_salt = 0
            partner_res_set = set()
        else:
            t_coords = np.array([a.coord for a in t_atoms])
            dmat = np.linalg.norm(t_coords[:, None, :] - p_coords[None, :, :], axis=-1)
            min_flat = int(np.argmin(dmat))
            _, min_j = divmod(min_flat, dmat.shape[1])
            min_d = float(dmat.min())
            npid, nprn, nprname, _, _, _ = partner_atoms[int(min_j)]
            nearest_partner = f"{npid}:{nprname}{nprn}"
            ii, jj = np.where(dmat <= CONTACT_CUTOFF_A)
            n_heavy = int(len(ii))
            n_polar = 0
            n_salt = 0
            partner_res_set = set()
            for i_idx, j_idx in zip(ii, jj):
                ta = t_atoms[int(i_idx)]
                pid, prn, prname, paname, paelem, _ = partner_atoms[int(j_idx)]
                dist = float(dmat[int(i_idx), int(j_idx)])
                partner_res_set.add(f"{pid}:{prname}{prn}")
                ta_elem = (ta.element or "").upper()
                if dist <= POLAR_CUTOFF_A and ta_elem in ("N", "O") and paelem in ("N", "O"):
                    n_polar += 1
                ta_pair = (rname, ta.get_name())
                pa_pair = (prname, paname)
                if dist <= SALT_CUTOFF_A and (
                    (ta_pair in ACIDIC_ATOMS and pa_pair in BASIC_ATOMS)
                    or (ta_pair in BASIC_ATOMS and pa_pair in ACIDIC_ATOMS)
                ):
                    n_salt += 1

        tot_heavy_pairs += n_heavy
        tot_polar_pairs += n_polar
        tot_salt_pairs += n_salt

        if bsa >= BSA_CONTACT_THRESH or n_heavy > 0:
            rows.append({
                "target_chain": target_chain_id,
                "resnum": rn,
                "resname": rname,
                "aa1": seq1(rname),
                "sasa_free_A2": round(s_free, 2),
                "sasa_complex_A2": round(s_comp, 2),
                "bsa_A2": round(bsa, 2),
                "min_dist_A": round(min_d, 2) if math.isfinite(min_d) else None,
                "nearest_partner_res": nearest_partner,
                "heavy_atom_contacts_4A": n_heavy,
                "candidate_polar_contacts_3p5A": n_polar,
                "salt_bridges_4A": n_salt,
                "partner_contacts": ";".join(sorted(partner_res_set)),
            })

    tot_bsa_partner = sum(
        max(0.0, sasa_free_p.get((pid, pr.id[1]), 0.0) - sasa_complex.get((pid, pr.id[1]), 0.0))
        for pid, res_list in p_map.items()
        for pr in res_list
    )

    summary = {
        "n_target_interface_residues": len([r for r in rows if r["bsa_A2"] >= BSA_CONTACT_THRESH]),
        "target_bsa_A2": round(tot_bsa_target, 2),
        "partner_bsa_A2": round(tot_bsa_partner, 2),
        "total_interface_bsa_A2": round(tot_bsa_target + tot_bsa_partner, 2),
        "heavy_atom_contacts_4A": tot_heavy_pairs,
        "candidate_polar_contacts_3p5A": tot_polar_pairs,
        "salt_bridges_4A": tot_salt_pairs,
        "interface_resnums": sorted({r["resnum"] for r in rows if r["bsa_A2"] >= BSA_CONTACT_THRESH}),
    }
    return rows, summary


def analyze_ligand_pocket(
    pdb_id: str,
    model,
    target_chain_id: str,
    ligand_resname: str,
    ligand_chain_id: Optional[str] = None,
) -> Tuple[List[dict], dict]:
    """Compute true TWO-SIDED 160-point Shrake–Rupley BSA (SOD1 + ligand partner) and heavy-atom contacts."""
    t_res = get_std_residues(model[target_chain_id], 1, 153)
    lig_res = [
        r
        for ch in model
        if (ligand_chain_id is None or ch.id == ligand_chain_id)
        for r in ch
        if r.id[0] != " " and r.resname == ligand_resname
    ]
    if not lig_res:
        return [], {
            "n_target_interface_residues": 0,
            "target_bsa_A2": 0.0,
            "partner_bsa_A2": 0.0,
            "total_interface_bsa_A2": 0.0,
            "heavy_atom_contacts_4A": 0,
            "interface_resnums": [],
        }
    sasa_free_t = compute_sasa_per_residue(pdb_id, {target_chain_id: t_res})
    # Put each ligand copy into its own pseudo-chain to avoid residue-id collisions across chains
    lig_map = {f"Z{idx}": [lr] for idx, lr in enumerate(lig_res)}
    sasa_free_l = compute_sasa_per_residue(pdb_id, lig_map)
    comp_map = {target_chain_id: t_res}
    comp_map.update(lig_map)
    sasa_complex = compute_sasa_per_residue(pdb_id, comp_map)
    lig_atoms = [a for lr in lig_res for a in heavy_atoms(lr)]
    l_coords = np.array([a.coord for a in lig_atoms])

    rows = []
    tot_bsa = 0.0
    tot_heavy = 0
    for tr in t_res:
        rn = tr.id[1]
        bsa = max(0.0, sasa_free_t[(target_chain_id, rn)] - sasa_complex[(target_chain_id, rn)])
        tot_bsa += bsa
        ta = heavy_atoms(tr)
        t_coords = np.array([a.coord for a in ta])
        dmat = np.linalg.norm(t_coords[:, None, :] - l_coords[None, :, :], axis=-1)
        min_d = float(dmat.min())
        n_heavy = int((dmat <= CONTACT_CUTOFF_A).sum())
        tot_heavy += n_heavy
        if bsa >= BSA_CONTACT_THRESH or n_heavy > 0:
            rows.append({
                "resnum": rn,
                "resname": tr.resname,
                "aa1": seq1(tr.resname),
                "bsa_A2": round(bsa, 2),
                "min_dist_A": round(min_d, 2),
                "heavy_atom_contacts_4A": n_heavy,
            })

    tot_lig_bsa = sum(
        max(0.0, sasa_free_l[(f"Z{idx}", lr.id[1])] - sasa_complex[(f"Z{idx}", lr.id[1])])
        for idx, lr in enumerate(lig_res)
    )
    t_round = round(tot_bsa, 2)
    l_round = round(tot_lig_bsa, 2)
    return rows, {
        "n_target_interface_residues": len([r for r in rows if r["bsa_A2"] >= BSA_CONTACT_THRESH]),
        "target_bsa_A2": t_round,
        "partner_bsa_A2": l_round,
        "total_interface_bsa_A2": round(t_round + l_round, 2),
        "heavy_atom_contacts_4A": tot_heavy,
        "n_ligand_copies": len(lig_res),
        "interface_resnums": sorted({r["resnum"] for r in rows if r["bsa_A2"] >= BSA_CONTACT_THRESH}),
    }


def ca_rmsd_chains(chain1, chain2, resnum_subset: Optional[Set[int]] = None, min_res: int = 1, max_res: int = 153) -> Tuple[float, int, Dict[int, float]]:
    """Optimal rigid-body Kabsch superposition on matched Cα atoms; returns (rmsd, n_matched, per_res_shift)."""
    c1 = {r.id[1]: r["CA"] for r in chain1 if r.id[0] == " " and "CA" in r and min_res <= r.id[1] <= max_res}
    c2 = {r.id[1]: r["CA"] for r in chain2 if r.id[0] == " " and "CA" in r and min_res <= r.id[1] <= max_res}
    common = sorted(set(c1.keys()) & set(c2.keys()))
    if resnum_subset is not None:
        common = [rn for rn in common if rn in resnum_subset]
    if len(common) < 3:
        return float("nan"), len(common), {}
    fixed = [c1[rn] for rn in common]
    moving = [c2[rn].copy() for rn in common]
    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    # Apply rot/tran to moving copies manually so original model coordinates stay untouched
    rot, tran = sup.rotran
    shifts = {}
    for rn in common:
        p1 = c1[rn].coord
        p2 = np.dot(c2[rn].coord, rot) + tran
        shifts[rn] = float(np.linalg.norm(p1 - p2))
    return float(sup.rms), len(common), shifts


def chain_sequence(chain, min_res: int = 1, max_res: int = 100) -> Tuple[str, Dict[int, str]]:
    res_map = {r.id[1]: seq1(r.resname) for r in chain if r.id[0] == " " and min_res <= r.id[1] <= max_res}
    seq = "".join(res_map[k] for k in sorted(res_map.keys()))
    return seq, res_map


def jaccard(set_a: Set[int], set_b: Set[int]) -> float:
    if not set_a and not set_b:
        return 0.0
    return len(set_a & set_b) / len(set_a | set_b)


def main():
    print("=== Module 1: SOD1 Structural SASA, Binder Pre-organization & Pathogenic Variant Audit ===")
    parser = MMCIFParser(QUIET=True)
    structures = {}
    metas = {}
    for pdb_id, _ in PDB_CATALOG:
        fp = download_cif(pdb_id)
        structures[pdb_id] = next(parser.get_structure(pdb_id, str(fp)).get_models())
        metas[pdb_id] = fetch_rcsb_meta(pdb_id)
        print(f"  Loaded {pdb_id} ({metas[pdb_id]['resolution_A']} Å, rel. {metas[pdb_id]['release_date']})")

    ot_sod1 = fetch_opentargets_sod1()
    als_assoc = next((r for r in ot_sod1["associatedDiseases"]["rows"] if r["disease"]["id"] == "MONDO_0004976"), None)
    ot_dt = {d["id"]: d["score"] for d in als_assoc["datatypeScores"]}
    print(
        f"  Open Targets SOD1 (ENSG00000142168) -> ALS (MONDO_0004976): overall={als_assoc['score']:.4f} | "
        f"genetic_association={ot_dt.get('genetic_association', 0):.4f} | clinical={ot_dt.get('clinical', 0):.4f} | "
        f"literature={ot_dt.get('literature', 0):.4f}"
    )

    clinvar_map = fetch_clinvar_sod1_variants()
    print(f"  Fetched live NCBI ClinVar annotations for {len(clinvar_map)} ALS-associated SOD1 variants.")

    # Inspect 23WU Q153 mean B-factor and refinement quality directly from structure/metadata
    q153_res = structures["23WU"]["A"][(" ", 153, " ")]
    q153_bfac = float(np.mean([a.bfactor for a in heavy_atoms(q153_res)]))
    print(
        f"  23WU refinement audit: mmCIF Rwork={metas['23WU']['r_work']} / Rfree={metas['23WU']['r_free']} "
        f"(Takahashi et al. 2026 Table 1: 0.2855/0.3351), solvent_atoms={metas['23WU']['solvent_atoms']}, "
        f"A:Q153 mean B-factor={q153_bfac:.1f} Å²"
    )

    # 1. Exact interface analyses (160-point Shrake–Rupley SASA)
    # 1a. 23WU NCS1 (A vs C) and NCS2 (B vs D) — mature SOD1 1..153 AND check full construct including GSHM tag (-2..153)
    rows_23wu_ac, sum_23wu_ac = analyze_protein_interface("23WU", structures["23WU"], "A", ["C"], 1, 153)
    rows_23wu_ac_full, sum_23wu_ac_full = analyze_protein_interface("23WU", structures["23WU"], "A", ["C"], -3, 153)
    rows_23wu_bd, sum_23wu_bd = analyze_protein_interface("23WU", structures["23WU"], "B", ["D"], 1, 153)
    rows_23wu_bd_full, sum_23wu_bd_full = analyze_protein_interface("23WU", structures["23WU"], "B", ["D"], -3, 153)
    # Also compute binder-side per-residue BSA (C vs A, D vs B)
    rows_23wu_ca, sum_23wu_ca = analyze_protein_interface("23WU", structures["23WU"], "C", ["A"], -1, 100)
    rows_23wu_db, sum_23wu_db = analyze_protein_interface("23WU", structures["23WU"], "D", ["B"], -1, 100)

    # Check if N-terminal GSHM tag makes any binder contact
    tag_ac = [r for r in rows_23wu_ac_full if r["resnum"] <= 0]
    tag_bd = [r for r in rows_23wu_bd_full if r["resnum"] <= 0]
    print(f"  23WU_A_C (NCS1, mature 1-153): {sum_23wu_ac['n_target_interface_residues']} SOD1 res, SOD1 BSA={sum_23wu_ac['target_bsa_A2']} Å², Binder BSA={sum_23wu_ac['partner_bsa_A2']} Å², Total={sum_23wu_ac['total_interface_bsa_A2']} Å², Polar≤3.5Å={sum_23wu_ac['candidate_polar_contacts_3p5A']}, Salt={sum_23wu_ac['salt_bridges_4A']}; tag contacts={len(tag_ac)}")
    print(f"  23WU_B_D (NCS2, mature 1-153): {sum_23wu_bd['n_target_interface_residues']} SOD1 res, SOD1 BSA={sum_23wu_bd['target_bsa_A2']} Å², Binder BSA={sum_23wu_bd['partner_bsa_A2']} Å², Total={sum_23wu_bd['total_interface_bsa_A2']} Å², Polar≤3.5Å={sum_23wu_bd['candidate_polar_contacts_3p5A']}, Salt={sum_23wu_bd['salt_bridges_4A']}; tag contacts={len(tag_bd)}")

    # 1b. Native WT homodimer interfaces (2C9V atomic 1.07 Å & 9XJ0 2026 serial synchrotron)
    rows_2c9v, sum_2c9v = analyze_protein_interface("2C9V", structures["2C9V"], "A", ["F"], 1, 153)
    rows_9xj0, sum_9xj0 = analyze_protein_interface("9XJ0", structures["9XJ0"], "A", ["B"], 1, 153)

    # 1c. Pathogenic ALS mutant homodimers (1UXM A4V, 2WKO G93A, 1OZT apo-H46R)
    rows_1uxm, sum_1uxm = analyze_protein_interface("1UXM", structures["1UXM"], "A", ["B"], 1, 153)
    rows_2wko, sum_2wko = analyze_protein_interface("2WKO", structures["2WKO"], "A", ["F"], 1, 153)
    rows_1ozt, sum_1ozt = analyze_protein_interface("1OZT", structures["1OZT"], "M", ["N"], 1, 153)

    # 1d. Cys111 small-molecule stabilizers (5O40 WT+ebselen [dual-adduct & single chain-A adduct], 6Z4G A4V+ebselen, 8CCX WT+S-XL6)
    rows_5o40_dim, sum_5o40_dim = analyze_protein_interface("5O40", structures["5O40"], "A", ["F"], 1, 153)
    rows_5o40_lig, sum_5o40_lig = analyze_ligand_pocket("5O40", structures["5O40"], "A", "9JT")
    rows_5o40_lig_single, sum_5o40_lig_single = analyze_ligand_pocket("5O40", structures["5O40"], "A", "9JT", ligand_chain_id="A")
    rows_6z4g_dim, sum_6z4g_dim = analyze_protein_interface("6Z4G", structures["6Z4G"], "AAA", ["BBB"], 1, 153)
    rows_6z4g_lig, sum_6z4g_lig = analyze_ligand_pocket("6Z4G", structures["6Z4G"], "AAA", "9JT")
    rows_8ccx_dim, sum_8ccx_dim = analyze_protein_interface("8CCX", structures["8CCX"], "A", ["F"], 1, 153)
    rows_8ccx_lig, sum_8ccx_lig = analyze_ligand_pocket("8CCX", structures["8CCX"], "A", "UDI")

    # 1e. Amyloid fibril stacking interfaces (7VZF WT fibril: middle chain B vs A+C; 8IHV H46R fibril: B vs A+C)
    rows_7vzf, sum_7vzf = analyze_protein_interface("7VZF", structures["7VZF"], "B", ["A", "C"], 1, 153)
    rows_8ihv, sum_8ihv = analyze_protein_interface("8IHV", structures["8IHV"], "B", ["A", "C"], 1, 153)
    ordered_7vzf = {r.id[1] for r in get_std_residues(structures["7VZF"]["A"], 1, 153)}
    ordered_8ihv = {r.id[1] for r in get_std_residues(structures["8IHV"]["A"], 1, 153)}

    # Sets for exact Jaccard comparisons
    set_ac = set(sum_23wu_ac["interface_resnums"])
    set_bd = set(sum_23wu_bd["interface_resnums"])
    set_2c9v = set(sum_2c9v["interface_resnums"])
    set_9xj0 = set(sum_9xj0["interface_resnums"])
    set_1uxm = set(sum_1uxm["interface_resnums"])
    set_2wko = set(sum_2wko["interface_resnums"])
    set_1ozt = set(sum_1ozt["interface_resnums"])
    set_5o40_lig = set(sum_5o40_lig["interface_resnums"])
    set_5o40_lig_single = set(sum_5o40_lig_single["interface_resnums"])
    set_6z4g_lig = set(sum_6z4g_lig["interface_resnums"])
    set_8ccx_lig = set(sum_8ccx_lig["interface_resnums"])
    set_7vzf_int = set(sum_7vzf["interface_resnums"])
    set_8ihv_int = set(sum_8ihv["interface_resnums"])

    print(f"  Jaccard(23WU_A_C vs 23WU_B_D NCS):  {jaccard(set_ac, set_bd):.4f} ({len(set_ac & set_bd)}/{len(set_ac | set_bd)})")
    print(f"  Jaccard(23WU_A_C vs 2C9V WT dimer): {jaccard(set_ac, set_2c9v):.4f} ({len(set_ac & set_2c9v)}/{len(set_ac | set_2c9v)})")
    print(f"  Jaccard(23WU_A_C vs 9XJ0 WT dimer): {jaccard(set_ac, set_9xj0):.4f} ({len(set_ac & set_9xj0)}/{len(set_ac | set_9xj0)})")
    print(f"  Jaccard(23WU_A_C vs 5O40 Ebselen dual/singleA): {jaccard(set_ac, set_5o40_lig):.4f} / {jaccard(set_ac, set_5o40_lig_single):.4f}")
    print(f"  Jaccard(23WU_A_C vs 8CCX S-XL6):    {jaccard(set_ac, set_8ccx_lig):.4f}")
    print(f"  Two-sided Ligand BSA: 5O40 dual={sum_5o40_lig['target_bsa_A2']}+{sum_5o40_lig['partner_bsa_A2']}={sum_5o40_lig['total_interface_bsa_A2']} Å² (singleA={sum_5o40_lig_single['target_bsa_A2']}+{sum_5o40_lig_single['partner_bsa_A2']}={sum_5o40_lig_single['total_interface_bsa_A2']}); 6Z4G={sum_6z4g_lig['target_bsa_A2']}+{sum_6z4g_lig['partner_bsa_A2']}={sum_6z4g_lig['total_interface_bsa_A2']} Å²; 8CCX={sum_8ccx_lig['target_bsa_A2']}+{sum_8ccx_lig['partner_bsa_A2']}={sum_8ccx_lig['total_interface_bsa_A2']} Å²")
    print(f"  23WU_A_C residues inside 7VZF WT amyloid fibril core: {len(set_ac & ordered_7vzf)}/{len(set_ac)} ({100*len(set_ac & ordered_7vzf)/len(set_ac):.1f}%)")
    print(f"  23WU_A_C residues inside 8IHV H46R amyloid fibril core: {len(set_ac & ordered_8ihv)}/{len(set_ac)} ({100*len(set_ac & ordered_8ihv)/len(set_ac):.1f}%)")
    print(f"  23WU_A_C SOD1 epitope residues: {sorted(set_ac)}")
    print(f"  2C9V WT homodimer residues:     {sorted(set_2c9v)}")
    print(f"  Overlap 23WU_A_C & 2C9V:        {sorted(set_ac & set_2c9v)}")

    # 2. Binder pre-organization & fold comparison (23WU C/D vs 23WS A-D vs 23WT A-E)
    seq_313_604, map_313_604 = chain_sequence(structures["23WU"]["C"], 1, 100)
    seq_313_apo, map_313_apo = chain_sequence(structures["23WS"]["A"], 1, 100)
    seq_13136, map_13136 = chain_sequence(structures["23WT"]["A"], 1, 98)

    # Pairwise sequence identity on aligned residue positions 1..100
    common_pos_313 = sorted(set(map_313_604) & set(map_313_apo))
    seq_id_313 = 100.0 * sum(map_313_604[p] == map_313_apo[p] for p in common_pos_313) / len(common_pos_313)
    rmsd_c_vs_23ws_a, n_c_23ws, _ = ca_rmsd_chains(structures["23WU"]["C"], structures["23WS"]["A"], min_res=1, max_res=100)
    rmsd_d_vs_23ws_a, n_d_23ws, _ = ca_rmsd_chains(structures["23WU"]["D"], structures["23WS"]["A"], min_res=1, max_res=100)
    rmsd_c_vs_d, n_c_d, _ = ca_rmsd_chains(structures["23WU"]["C"], structures["23WU"]["D"], min_res=1, max_res=100)
    # Check all 4 chains of 23WS vs 23WU:C
    ws_rmsds = [ca_rmsd_chains(structures["23WU"]["C"], structures["23WS"][ch], min_res=1, max_res=100)[0] for ch in ["A", "B", "C", "D"]]
    # Check 23WT (#13136) vs 23WU:C and 23WS:A
    rmsd_c_vs_23wt_a, n_c_23wt, _ = ca_rmsd_chains(structures["23WU"]["C"], structures["23WT"]["A"], min_res=1, max_res=98)
    rmsd_23ws_vs_23wt, n_ws_wt, _ = ca_rmsd_chains(structures["23WS"]["A"], structures["23WT"]["A"], min_res=1, max_res=98)
    common_pos_wt = sorted(set(map_313_604) & set(map_13136))
    seq_id_313_vs_13136 = 100.0 * sum(map_313_604[p] == map_13136[p] for p in common_pos_wt) / len(common_pos_wt)

    print(f"  Binder #313-604 (23WU:C) vs apo #313 (23WS:A): seq_id={seq_id_313:.1f}% ({sum(map_313_604[p] == map_313_apo[p] for p in common_pos_313)}/{len(common_pos_313)}), Cα RMSD={rmsd_c_vs_23ws_a:.3f} Å (n={n_c_23ws}); 23WS A-D range={min(ws_rmsds):.3f}-{max(ws_rmsds):.3f} Å")
    print(f"  Binder #313-604 NCS C vs D: Cα RMSD={rmsd_c_vs_d:.3f} Å (n={n_c_d})")
    print(f"  Binder #313-604 (23WU:C) vs apo #13136 (23WT:A): pos-aligned seq_id={seq_id_313_vs_13136:.1f}%, Cα RMSD={rmsd_c_vs_23wt_a:.3f} Å (n={n_c_23wt}); 23WS vs 23WT RMSD={rmsd_23ws_vs_23wt:.3f} Å")

    # 3. SOD1 monomer backbone superposition (23WU:A vs WT 2C9V:A, 9XJ0:A, 1UXM:A, 2WKO:A, 1OZT:M, 5O40:A, 8CCX:A, 23WU:B)
    sod1_rmsd_stats = {}
    for key, pid, ch in [
        ("23WU_B", "23WU", "B"),
        ("2C9V_A", "2C9V", "A"),
        ("9XJ0_A", "9XJ0", "A"),
        ("1UXM_A", "1UXM", "A"),
        ("2WKO_A", "2WKO", "A"),
        ("1OZT_M", "1OZT", "M"),
        ("5O40_A", "5O40", "A"),
        ("6Z4G_AAA", "6Z4G", "AAA"),
        ("8CCX_A", "8CCX", "A"),
    ]:
        rmsd_all, n_all, shifts_all = ca_rmsd_chains(structures["23WU"]["A"], structures[pid][ch], min_res=1, max_res=153)
        rmsd_ep, n_ep, _ = ca_rmsd_chains(structures["23WU"]["A"], structures[pid][ch], resnum_subset=set_ac, min_res=1, max_res=153)
        sod1_rmsd_stats[key] = (rmsd_all, n_all, rmsd_ep, n_ep, shifts_all)
        print(f"  SOD1 Cα RMSD (23WU:A vs {key:8s}): global={rmsd_all:.3f} Å (n={n_all}), epitope={rmsd_ep:.3f} Å (n={n_ep})")

    # 4. Write CSV 1: sod1_pdb_interface_sasa.csv (per-residue BSA & contacts for 23WU_A_C, 23WU_B_D, 2C9V, 9XJ0, 1UXM, 2WKO, 1OZT, 7VZF)
    sasa_csv_rows = []
    # Build lookup dicts for cross-annotation on 23WU rows
    map_bd = {r["resnum"]: r for r in rows_23wu_bd}
    map_2c9v = {r["resnum"]: r for r in rows_2c9v}
    map_9xj0 = {r["resnum"]: r for r in rows_9xj0}
    map_7vzf = {r["resnum"]: r for r in rows_7vzf}
    map_5o40l = {r["resnum"]: r for r in rows_5o40_lig}
    map_8ccxl = {r["resnum"]: r for r in rows_8ccx_lig}

    for cid_label, rows in [
        ("23WU_A_C_NCS1_SOD1", rows_23wu_ac),
        ("23WU_B_D_NCS2_SOD1", rows_23wu_bd),
        ("23WU_C_A_NCS1_BINDER", rows_23wu_ca),
        ("23WU_D_B_NCS2_BINDER", rows_23wu_db),
        ("2C9V_A_F_WT_HOMODIMER", rows_2c9v),
        ("9XJ0_A_B_WT_2026_HOMODIMER", rows_9xj0),
        ("1UXM_A_B_A4V_HOMODIMER", rows_1uxm),
        ("2WKO_A_F_G93A_HOMODIMER", rows_2wko),
        ("1OZT_M_N_H46R_HOMODIMER", rows_1ozt),
        ("7VZF_B_AC_WT_AMYLOID_FIBRIL", rows_7vzf),
        ("8IHV_B_AC_H46R_AMYLOID_FIBRIL", rows_8ihv),
    ]:
        is_sod1 = not cid_label.endswith("BINDER")
        for r in rows:
            rn = r["resnum"]
            sasa_csv_rows.append({
                "complex_id": cid_label,
                "chain": r["target_chain"],
                "resnum": rn,
                "resname": r["resname"],
                "aa1": r["aa1"],
                "sasa_free_A2": f"{r['sasa_free_A2']:.2f}",
                "sasa_complex_A2": f"{r['sasa_complex_A2']:.2f}",
                "bsa_A2": f"{r['bsa_A2']:.2f}",
                "min_dist_A": f"{r['min_dist_A']:.2f}" if r["min_dist_A"] is not None else "",
                "nearest_partner_res": r.get("nearest_partner_res", ""),
                "heavy_atom_contacts_4A": r["heavy_atom_contacts_4A"],
                "candidate_polar_contacts_3p5A_unvalidated_geom": r["candidate_polar_contacts_3p5A"],
                "salt_bridges_4A": r["salt_bridges_4A"],
                "in_23WU_NCS1_epitope": str(rn in set_ac) if is_sod1 else "NA",
                "in_2C9V_WT_dimer_interface": str(rn in set_2c9v) if is_sod1 else "NA",
                "in_7VZF_WT_fibril_core": str(rn in ordered_7vzf) if is_sod1 else "NA",
                "in_8IHV_H46R_fibril_core": str(rn in ordered_8ihv) if is_sod1 else "NA",
                "engineered_23WU_mut": CONSTRUCT_MUTS_23WU.get(rn, "WT") if is_sod1 else "DeNovoBinder",
                "partner_contacts": r["partner_contacts"],
            })

    fp1 = BASE_DIR / "sod1_pdb_interface_sasa.csv"
    with fp1.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(sasa_csv_rows[0].keys()))
        w.writeheader()
        w.writerows(sasa_csv_rows)
    print(f"  Wrote {fp1.name} ({len(sasa_csv_rows)} rows)")

    # 5. Write CSV 2: sod1_complex_comparison.csv
    comp_rows = []
    def _add_comp(
        comp_id, pdb_id, role, chains_desc, n_int, t_bsa, p_bsa, tot_bsa,
        n_heavy, n_polar, n_salt, j_ac, j_2c9v, j_7vzf_ord, ca_rmsd_str, notes
    ):
        m = metas[pdb_id]
        comp_rows.append({
            "comparison_id": comp_id,
            "pdb_id": pdb_id,
            "release_date": m["release_date"],
            "resolution_A": f"{m['resolution_A']:.2f}" if m["resolution_A"] else "",
            "method": m["method"],
            "structural_class": role,
            "chains_analyzed": chains_desc,
            "n_sod1_interface_residues": n_int,
            "sod1_bsa_A2": f"{t_bsa:.2f}",
            "partner_bsa_A2": f"{p_bsa:.2f}",
            "total_interface_bsa_A2": f"{tot_bsa:.2f}",
            "heavy_atom_contacts_4A": n_heavy,
            "candidate_polar_contacts_3p5A": n_polar,
            "salt_bridges_4A": n_salt,
            "jaccard_vs_23WU_NCS1": f"{j_ac:.4f}",
            "jaccard_vs_2C9V_WT_dimer": f"{j_2c9v:.4f}",
            "frac_in_7VZF_fibril_core": j_7vzf_ord,
            "ca_rmsd_vs_23WU_A": ca_rmsd_str,
            "notes": notes,
        })

    _add_comp(
        "23WU_A_C_NCS1", "23WU", "DeNovo_Monomer_Binder_Complex", "SOD1:A vs #313-604:C",
        sum_23wu_ac["n_target_interface_residues"], sum_23wu_ac["target_bsa_A2"],
        sum_23wu_ac["partner_bsa_A2"], sum_23wu_ac["total_interface_bsa_A2"],
        sum_23wu_ac["heavy_atom_contacts_4A"], sum_23wu_ac["candidate_polar_contacts_3p5A"],
        sum_23wu_ac["salt_bridges_4A"], 1.0000, jaccard(set_ac, set_2c9v),
        f"{len(set_ac & ordered_7vzf)}/{len(set_ac)} ({100*len(set_ac & ordered_7vzf)/len(set_ac):.1f}%)",
        "0.000 (ref)",
        f"Takahashi et al. Commun Chem 2026 (DOI:10.1038/s42004-026-02200-6); 7-mut apo/SS-free SOD1MM (C6S/C57S/H63A/H80A/D83A/C111S/C146S); 43/153 disordered (D11, Loop IV 50-80, Loop VII 131-141); GSHM tag -3..0 (G-3 disordered, SHM -2..0 resolved, 0 binder contacts) & #313-604 HRV3C GP -1..0; Rwork=0.2855/Rfree=0.3351 (mmCIF 0.2906/0.3439, 0 solvent atoms), Q153 mean B={q153_bfac:.1f} Å²"
    )
    _add_comp(
        "23WU_B_D_NCS2", "23WU", "DeNovo_Monomer_Binder_Complex", "SOD1:B vs #313-604:D",
        sum_23wu_bd["n_target_interface_residues"], sum_23wu_bd["target_bsa_A2"],
        sum_23wu_bd["partner_bsa_A2"], sum_23wu_bd["total_interface_bsa_A2"],
        sum_23wu_bd["heavy_atom_contacts_4A"], sum_23wu_bd["candidate_polar_contacts_3p5A"],
        sum_23wu_bd["salt_bridges_4A"], jaccard(set_bd, set_ac), jaccard(set_bd, set_2c9v),
        f"{len(set_bd & ordered_7vzf)}/{len(set_bd)} ({100*len(set_bd & ordered_7vzf)/len(set_bd):.1f}%)",
        f"{sod1_rmsd_stats['23WU_B'][0]:.3f} (n={sod1_rmsd_stats['23WU_B'][1]})",
        f"Second NCS copy; 48/153 disordered (D11, 50-79, 126-141, Q153); net 109.17 Å² lower SOD1 BSA = 129.78 Å² Q153 disorder minus 20.61 Å² offsetting gains across remaining contacts; C146S 2.68 Å² NCS1 / 0.00 Å² NCS2; binder C vs D Cα RMSD={rmsd_c_vs_d:.3f} Å; tag contacts={len(tag_bd)}"
    )
    _add_comp(
        "23WS_A_Apo313", "23WS", "Apo_DeNovo_Binder_Parent", "Binder #313:A-D (apo)",
        0, 0.0, 0.0, 0.0, 0, 0, 0, 0.0, 0.0, "NA",
        f"Binder vs 23WU:C = {rmsd_c_vs_23ws_a:.3f} Å (n={n_c_23ws})",
        f"Parent apo binder #313 (1.80 Å); {seq_id_313:.1f}% seq identity to affinity-matured #313-604 (23WU:C), showing conserved pre-organized scaffold (23WS A-D RMSD {min(ws_rmsds):.3f}-{max(ws_rmsds):.3f} Å)"
    )
    _add_comp(
        "23WT_A_Apo13136", "23WT", "Apo_DeNovo_NonBinder", "Non-binder #13136:A-E (apo)",
        0, 0.0, 0.0, 0.0, 0, 0, 0, 0.0, 0.0, "NA",
        f"Binder vs 23WU:C = {rmsd_c_vs_23wt_a:.3f} Å (n={n_c_23wt})",
        f"Folded apo non-binder #13136 (3.00 Å; designed at the same SOD1 dimer interface, no detectable BLI binding to SOD1MM per Takahashi et al. Commun Chem 2026 DOI:10.1038/s42004-026-02200-6); {seq_id_313_vs_13136:.1f}% pos-aligned seq identity vs #313-604; RMSD vs 23WS:A = {rmsd_23ws_vs_23wt:.3f} Å"
    )
    _add_comp(
        "2C9V_A_F_WT", "2C9V", "Native_WT_Homodimer", "SOD1:A vs SOD1:F",
        sum_2c9v["n_target_interface_residues"], sum_2c9v["target_bsa_A2"],
        sum_2c9v["partner_bsa_A2"], sum_2c9v["total_interface_bsa_A2"],
        sum_2c9v["heavy_atom_contacts_4A"], sum_2c9v["candidate_polar_contacts_3p5A"],
        sum_2c9v["salt_bridges_4A"], jaccard(set_2c9v, set_ac), 1.0000,
        f"{len(set_2c9v & ordered_7vzf)}/{len(set_2c9v)} ({100*len(set_2c9v & ordered_7vzf)/len(set_2c9v):.1f}%)",
        f"{sod1_rmsd_stats['2C9V_A'][0]:.3f} (ep {sod1_rmsd_stats['2C9V_A'][2]:.3f})",
        "Atomic-resolution (1.07 Å, PMID:16406071) Cu,Zn-SOD1 native homodimer benchmark; includes F50-G51-D52-N53 Loop IV contacts disordered in monomeric 23WU"
    )
    _add_comp(
        "9XJ0_A_B_WT2026", "9XJ0", "Native_WT_Homodimer_2026", "SOD1:A vs SOD1:B",
        sum_9xj0["n_target_interface_residues"], sum_9xj0["target_bsa_A2"],
        sum_9xj0["partner_bsa_A2"], sum_9xj0["total_interface_bsa_A2"],
        sum_9xj0["heavy_atom_contacts_4A"], sum_9xj0["candidate_polar_contacts_3p5A"],
        sum_9xj0["salt_bridges_4A"], jaccard(set_9xj0, set_ac), jaccard(set_9xj0, set_2c9v),
        f"{len(set_9xj0 & ordered_7vzf)}/{len(set_9xj0)} ({100*len(set_9xj0 & ordered_7vzf)/len(set_9xj0):.1f}%)",
        f"{sod1_rmsd_stats['9XJ0_A'][0]:.3f} (ep {sod1_rmsd_stats['9XJ0_A'][2]:.3f})",
        "2026-04-01 room-temperature serial synchrotron WT SOD1 homodimer (DOI:10.47493/abantmedj.1817591)"
    )
    _add_comp(
        "1UXM_A_B_A4V", "1UXM", "ALS_Mutant_Homodimer", "A4V SOD1:A vs B",
        sum_1uxm["n_target_interface_residues"], sum_1uxm["target_bsa_A2"],
        sum_1uxm["partner_bsa_A2"], sum_1uxm["total_interface_bsa_A2"],
        sum_1uxm["heavy_atom_contacts_4A"], sum_1uxm["candidate_polar_contacts_3p5A"],
        sum_1uxm["salt_bridges_4A"], jaccard(set_1uxm, set_ac), jaccard(set_1uxm, set_2c9v),
        f"{len(set_1uxm & ordered_7vzf)}/{len(set_1uxm)} ({100*len(set_1uxm & ordered_7vzf)/len(set_1uxm):.1f}%)",
        f"{sod1_rmsd_stats['1UXM_A'][0]:.3f} (ep {sod1_rmsd_stats['1UXM_A'][2]:.3f})",
        "Pathogenic A4V dimer-destabilizing ALS mutant crystal structure"
    )
    _add_comp(
        "2WKO_A_F_G93A", "2WKO", "ALS_Mutant_Homodimer", "G93A SOD1:A vs F",
        sum_2wko["n_target_interface_residues"], sum_2wko["target_bsa_A2"],
        sum_2wko["partner_bsa_A2"], sum_2wko["total_interface_bsa_A2"],
        sum_2wko["heavy_atom_contacts_4A"], sum_2wko["candidate_polar_contacts_3p5A"],
        sum_2wko["salt_bridges_4A"], jaccard(set_2wko, set_ac), jaccard(set_2wko, set_2c9v),
        f"{len(set_2wko & ordered_7vzf)}/{len(set_2wko)} ({100*len(set_2wko & ordered_7vzf)/len(set_2wko):.1f}%)",
        f"{sod1_rmsd_stats['2WKO_A'][0]:.3f} (ep {sod1_rmsd_stats['2WKO_A'][2]:.3f})",
        "Pathogenic G93A metal-loaded ALS mutant crystal structure"
    )
    _add_comp(
        "1OZT_M_N_H46R", "1OZT", "ALS_Mutant_Homodimer", "apo-H46R SOD1:M vs N",
        sum_1ozt["n_target_interface_residues"], sum_1ozt["target_bsa_A2"],
        sum_1ozt["partner_bsa_A2"], sum_1ozt["total_interface_bsa_A2"],
        sum_1ozt["heavy_atom_contacts_4A"], sum_1ozt["candidate_polar_contacts_3p5A"],
        sum_1ozt["salt_bridges_4A"], jaccard(set_1ozt, set_ac), jaccard(set_1ozt, set_2c9v),
        f"{len(set_1ozt & ordered_7vzf)}/{len(set_1ozt)} ({100*len(set_1ozt & ordered_7vzf)/len(set_1ozt):.1f}%)",
        f"{sod1_rmsd_stats['1OZT_M'][0]:.3f} (ep {sod1_rmsd_stats['1OZT_M'][2]:.3f})",
        "Pathogenic apo-H46R Cu-site ALS mutant crystal structure"
    )
    _add_comp(
        "5O40_Ebselen_Cys111", "5O40", "SmallMolecule_Cys111_Stabilizer", "WT SOD1:A vs Dual Ebselen (9JT A+F)",
        sum_5o40_lig["n_target_interface_residues"], sum_5o40_lig["target_bsa_A2"],
        sum_5o40_lig["partner_bsa_A2"], sum_5o40_lig["total_interface_bsa_A2"],
        sum_5o40_lig["heavy_atom_contacts_4A"], 0, 0,
        jaccard(set_5o40_lig, set_ac), jaccard(set_5o40_lig, set_2c9v),
        f"{len(set_5o40_lig & ordered_7vzf)}/{max(1, len(set_5o40_lig))}",
        f"{sod1_rmsd_stats['5O40_A'][0]:.3f} (ep {sod1_rmsd_stats['5O40_A'][2]:.3f})",
        f"Rigid-overlay steric overlap hypothesis: dual covalent selenylsulfide ebselen adducts in Cys111 groove (two-sided BSA 136.47+171.46=307.93 Å²; single chain-A adduct Jaccard={jaccard(set_5o40_lig_single, set_ac):.4f}; homodimer BSA={sum_5o40_dim['total_interface_bsa_A2']} Å²); pocket residues={sum_5o40_lig['interface_resnums']}"
    )
    _add_comp(
        "5O40_Ebselen_SingleChainA_Cys111", "5O40", "SmallMolecule_Cys111_Stabilizer", "WT SOD1:A vs Single Chain-A Ebselen (9JT:A)",
        sum_5o40_lig_single["n_target_interface_residues"], sum_5o40_lig_single["target_bsa_A2"],
        sum_5o40_lig_single["partner_bsa_A2"], sum_5o40_lig_single["total_interface_bsa_A2"],
        sum_5o40_lig_single["heavy_atom_contacts_4A"], 0, 0,
        jaccard(set_5o40_lig_single, set_ac), jaccard(set_5o40_lig_single, set_2c9v),
        f"{len(set_5o40_lig_single & ordered_7vzf)}/{max(1, len(set_5o40_lig_single))}",
        f"{sod1_rmsd_stats['5O40_A'][0]:.3f} (ep {sod1_rmsd_stats['5O40_A'][2]:.3f})",
        f"Single chain-A covalent ebselen adduct at Cys111 (two-sided BSA {sum_5o40_lig_single['target_bsa_A2']}+{sum_5o40_lig_single['partner_bsa_A2']}={sum_5o40_lig_single['total_interface_bsa_A2']} Å²; rigid-overlay steric overlap hypothesis); pocket residues={sum_5o40_lig_single['interface_resnums']}"
    )
    _add_comp(
        "6Z4G_A4V_Ebselen", "6Z4G", "SmallMolecule_Cys111_Stabilizer", "A4V SOD1:AAA vs Dual Ebselen (9JT AAA+BBB)",
        sum_6z4g_lig["n_target_interface_residues"], sum_6z4g_lig["target_bsa_A2"],
        sum_6z4g_lig["partner_bsa_A2"], sum_6z4g_lig["total_interface_bsa_A2"],
        sum_6z4g_lig["heavy_atom_contacts_4A"], 0, 0,
        jaccard(set_6z4g_lig, set_ac), jaccard(set_6z4g_lig, set_2c9v),
        f"{len(set_6z4g_lig & ordered_7vzf)}/{max(1, len(set_6z4g_lig))}",
        f"{sod1_rmsd_stats['6Z4G_AAA'][0]:.3f} (ep {sod1_rmsd_stats['6Z4G_AAA'][2]:.3f})",
        f"Rigid-overlay steric overlap hypothesis: A4V mutant dimer stabilized by dual Cys111 ebselen adducts (two-sided BSA {sum_6z4g_lig['target_bsa_A2']}+{sum_6z4g_lig['partner_bsa_A2']}={sum_6z4g_lig['total_interface_bsa_A2']} Å²; homodimer BSA={sum_6z4g_dim['total_interface_bsa_A2']} Å²); pocket residues={sum_6z4g_lig['interface_resnums']}"
    )
    _add_comp(
        "8CCX_SXL6_Cys111", "8CCX", "SmallMolecule_Cys111_Crosslinker", "WT SOD1:A vs S-XL6 (UDI)",
        sum_8ccx_lig["n_target_interface_residues"], sum_8ccx_lig["target_bsa_A2"],
        sum_8ccx_lig["partner_bsa_A2"], sum_8ccx_lig["total_interface_bsa_A2"],
        sum_8ccx_lig["heavy_atom_contacts_4A"], 0, 0,
        jaccard(set_8ccx_lig, set_ac), jaccard(set_8ccx_lig, set_2c9v),
        f"{len(set_8ccx_lig & ordered_7vzf)}/{max(1, len(set_8ccx_lig))}",
        f"{sod1_rmsd_stats['8CCX_A'][0]:.3f} (ep {sod1_rmsd_stats['8CCX_A'][2]:.3f})",
        f"Rigid-overlay steric overlap hypothesis: covalent cross-dimer Cys111-Cys111 bridge S-XL6 (two-sided BSA {sum_8ccx_lig['target_bsa_A2']}+{sum_8ccx_lig['partner_bsa_A2']}={sum_8ccx_lig['total_interface_bsa_A2']} Å²; homodimer BSA={sum_8ccx_dim['total_interface_bsa_A2']} Å²); pocket residues={sum_8ccx_lig['interface_resnums']}"
    )
    _add_comp(
        "7VZF_WT_AmyloidFibril", "7VZF", "Amyloid_Fibril_CryoEM", "Fibril B stacked vs A+C",
        sum_7vzf["n_target_interface_residues"], sum_7vzf["target_bsa_A2"],
        sum_7vzf["partner_bsa_A2"], sum_7vzf["total_interface_bsa_A2"],
        sum_7vzf["heavy_atom_contacts_4A"], sum_7vzf["candidate_polar_contacts_3p5A"],
        sum_7vzf["salt_bridges_4A"], jaccard(set_7vzf_int, set_ac), jaccard(set_7vzf_int, set_2c9v),
        "121/121 (100.0%)",
        "Non-native cross-beta fold",
        f"Full-length human SOD1 amyloid fibril core (ordered 3-55 & 86-153); captures {len(set_ac & ordered_7vzf)}/{len(set_ac)} of 23WU binder epitope residues"
    )
    _add_comp(
        "8IHV_H46R_AmyloidFibril", "8IHV", "Amyloid_Fibril_CryoEM", "H46R Fibril B stacked vs A+C",
        sum_8ihv["n_target_interface_residues"], sum_8ihv["target_bsa_A2"],
        sum_8ihv["partner_bsa_A2"], sum_8ihv["total_interface_bsa_A2"],
        sum_8ihv["heavy_atom_contacts_4A"], sum_8ihv["candidate_polar_contacts_3p5A"],
        sum_8ihv["salt_bridges_4A"], jaccard(set_8ihv_int, set_ac), jaccard(set_8ihv_int, set_2c9v),
        f"{len(ordered_8ihv & ordered_7vzf)}/{len(ordered_8ihv)} ({100*len(ordered_8ihv & ordered_7vzf)/len(ordered_8ihv):.1f}%)",
        "Non-native C-term fibril fold",
        f"H46R mutant amyloid fibril core (ordered 85-153); captures {len(set_ac & ordered_8ihv)}/{len(set_ac)} of 23WU binder epitope residues"
    )

    fp2 = BASE_DIR / "sod1_complex_comparison.csv"
    with fp2.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(comp_rows[0].keys()))
        w.writeheader()
        w.writerows(comp_rows)
    print(f"  Wrote {fp2.name} ({len(comp_rows)} rows)")

    # 6. Write CSV 3: sod1_variant_contact_audit.csv
    # Precompute min distance & exact nearest partner residue from every resolved SOD1 residue in 23WU:A and 23WU:B to binder C / D
    def min_dist_and_partner(model, sc_id, bc_id, rn):
        if (" ", rn, " ") not in model[sc_id]:
            return None, "NA"
        sa = heavy_atoms(model[sc_id][(" ", rn, " ")])
        sc = np.array([a.coord for a in sa])
        best_d = float("inf")
        best_lbl = "NA"
        for pr in get_std_residues(model[bc_id]):
            pa = heavy_atoms(pr)
            if not pa:
                continue
            bc = np.array([a.coord for a in pa])
            d = float(np.linalg.norm(sc[:, None, :] - bc[None, :, :], axis=-1).min())
            if d < best_d:
                best_d = d
                best_lbl = f"{bc_id}:{pr.resname}{pr.id[1]}"
        return (best_d if math.isfinite(best_d) else None), best_lbl

    map_ac = {r["resnum"]: r for r in rows_23wu_ac}
    resolved_23wu_a = {r.id[1] for r in get_std_residues(structures["23WU"]["A"], 1, 153)}
    resolved_23wu_b = {r.id[1] for r in get_std_residues(structures["23WU"]["B"], 1, 153)}
    shifts_1uxm = sod1_rmsd_stats["1UXM_A"][4]
    shifts_2wko = sod1_rmsd_stats["2WKO_A"][4]
    shifts_1ozt = sod1_rmsd_stats["1OZT_M"][4]

    var_rows = []
    for label, mpos, wt3, mut3, hgvs_p, clin_note in ALS_VARIANTS:
        cv = clinvar_map.get(label, {})
        in_res_a = mpos in resolved_23wu_a
        in_res_b = mpos in resolved_23wu_b
        status_a = "RESOLVED_IN_23WU_A" if in_res_a else "DISORDERED_UNMODELED_IN_CONSTRUCT"
        status_b = "RESOLVED_IN_23WU_B" if in_res_b else "DISORDERED_UNMODELED_IN_CONSTRUCT"
        bsa_ac = (map_ac[mpos]["bsa_A2"] if mpos in map_ac else 0.0) if in_res_a else None
        bsa_bd = (map_bd[mpos]["bsa_A2"] if mpos in map_bd else 0.0) if in_res_b else None
        d_ac, np_ac = min_dist_and_partner(structures["23WU"], "A", "C", mpos)
        d_bd, np_bd = min_dist_and_partner(structures["23WU"], "B", "D", mpos)
        hc_ac = (map_ac[mpos]["heavy_atom_contacts_4A"] if mpos in map_ac else 0) if in_res_a else "NA"
        pc_ac = (map_ac[mpos]["candidate_polar_contacts_3p5A"] if mpos in map_ac else 0) if in_res_a else "NA"
        bsa_2c9v = map_2c9v[mpos]["bsa_A2"] if mpos in map_2c9v else 0.0
        in_7vzf = mpos in ordered_7vzf
        in_8ihv = mpos in ordered_8ihv
        in_5o40 = mpos in set_5o40_lig
        in_8ccx = mpos in set_8ccx_lig
        sh_a4v = shifts_1uxm.get(mpos)
        sh_g93a = shifts_2wko.get(mpos)
        sh_h46r = shifts_1ozt.get(mpos)

        if (bsa_ac is not None and bsa_ac >= BSA_CONTACT_THRESH) or (d_ac is not None and d_ac <= CONTACT_CUTOFF_A):
            hyp = "DIRECT_INTERFACE_CONTACT_ESCAPE_HYPOTHESIS"
        elif d_ac is not None and d_ac <= 8.0:
            hyp = "PROXIMAL_SECOND_SHELL_ALLOSTERIC_HYPOTHESIS"
        else:
            hyp = "DISTAL_FOLDING_DESTABILIZATION_HYPOTHESIS"

        var_rows.append({
            "variant_mature": label,
            "mature_pos": mpos,
            "hgvs_NP_000445_1": hgvs_p,
            "clinvar_variation_id": cv.get("clinvar_variation_id", ""),
            "clinvar_significance": cv.get("clinvar_significance", ""),
            "clinvar_review_status": cv.get("clinvar_review_status", ""),
            "status_23WU_A": status_a,
            "status_23WU_B": status_b,
            "bsa_23WU_NCS1_A2": f"{bsa_ac:.2f}" if bsa_ac is not None else "NA",
            "bsa_23WU_NCS2_A2": f"{bsa_bd:.2f}" if bsa_bd is not None else "NA",
            "min_dist_23WU_NCS1_A": f"{d_ac:.2f}" if d_ac is not None else "NA",
            "nearest_partner_23WU_NCS1": np_ac,
            "min_dist_23WU_NCS2_A": f"{d_bd:.2f}" if d_bd is not None else "NA",
            "nearest_partner_23WU_NCS2": np_bd,
            "heavy_contacts_23WU_NCS1": hc_ac,
            "polar_contacts_23WU_NCS1": pc_ac,
            "bsa_2C9V_WT_dimer_A2": f"{bsa_2c9v:.2f}",
            "in_7VZF_WT_fibril_core": str(in_7vzf),
            "in_8IHV_H46R_fibril_core": str(in_8ihv),
            "in_5O40_ebselen_pocket": str(in_5o40),
            "in_8CCX_SXL6_pocket": str(in_8ccx),
            "ca_shift_1UXM_A4V_A": f"{sh_a4v:.2f}" if sh_a4v is not None else "NA",
            "ca_shift_2WKO_G93A_A": f"{sh_g93a:.2f}" if sh_g93a is not None else "NA",
            "ca_shift_1OZT_H46R_A": f"{sh_h46r:.2f}" if sh_h46r is not None else "NA",
            "biophysical_hypothesis_class": hyp,
            "clinical_context": clin_note,
        })

    # Also append the 7 engineered 23WU construct mutations as explicitly tagged rows for full auditability
    # Strictly export NA (never 0.00) when disordered/unmodeled (e.g., C57S, H63A, H80A [A], D83A)
    for mpos, mlabel in sorted(CONSTRUCT_MUTS_23WU.items()):
        in_res_a = mpos in resolved_23wu_a
        in_res_b = mpos in resolved_23wu_b
        bsa_ac = (map_ac[mpos]["bsa_A2"] if mpos in map_ac else 0.0) if in_res_a else None
        bsa_bd = (map_bd[mpos]["bsa_A2"] if mpos in map_bd else 0.0) if in_res_b else None
        d_ac, np_ac = min_dist_and_partner(structures["23WU"], "A", "C", mpos)
        d_bd, np_bd = min_dist_and_partner(structures["23WU"], "B", "D", mpos)
        bsa_2c9v = map_2c9v[mpos]["bsa_A2"] if mpos in map_2c9v else 0.0
        var_rows.append({
            "variant_mature": f"CONSTRUCT_{mlabel}",
            "mature_pos": mpos,
            "hgvs_NP_000445_1": f"Engineered_23WU_{mlabel}",
            "clinvar_variation_id": "ENGINEERED_CONSTRUCT",
            "clinvar_significance": "Construct_Apo_Disulfide_Free_Mimetic",
            "clinvar_review_status": "PDB_23WU_Entity1",
            "status_23WU_A": "RESOLVED_IN_23WU_A" if in_res_a else "DISORDERED_UNMODELED_IN_CONSTRUCT",
            "status_23WU_B": "RESOLVED_IN_23WU_B" if in_res_b else "DISORDERED_UNMODELED_IN_CONSTRUCT",
            "bsa_23WU_NCS1_A2": f"{bsa_ac:.2f}" if bsa_ac is not None else "NA",
            "bsa_23WU_NCS2_A2": f"{bsa_bd:.2f}" if bsa_bd is not None else "NA",
            "min_dist_23WU_NCS1_A": f"{d_ac:.2f}" if d_ac is not None else "NA",
            "nearest_partner_23WU_NCS1": np_ac,
            "min_dist_23WU_NCS2_A": f"{d_bd:.2f}" if d_bd is not None else "NA",
            "nearest_partner_23WU_NCS2": np_bd,
            "heavy_contacts_23WU_NCS1": (map_ac[mpos]["heavy_atom_contacts_4A"] if mpos in map_ac else 0) if in_res_a else "NA",
            "polar_contacts_23WU_NCS1": (map_ac[mpos]["candidate_polar_contacts_3p5A"] if mpos in map_ac else 0) if in_res_a else "NA",
            "bsa_2C9V_WT_dimer_A2": f"{bsa_2c9v:.2f}",
            "in_7VZF_WT_fibril_core": str(mpos in ordered_7vzf),
            "in_8IHV_H46R_fibril_core": str(mpos in ordered_8ihv),
            "in_5O40_ebselen_pocket": str(mpos in set_5o40_lig),
            "in_8CCX_SXL6_pocket": str(mpos in set_8ccx_lig),
            "ca_shift_1UXM_A4V_A": f"{shifts_1uxm[mpos]:.2f}" if mpos in shifts_1uxm else "NA",
            "ca_shift_2WKO_G93A_A": f"{shifts_2wko[mpos]:.2f}" if mpos in shifts_2wko else "NA",
            "ca_shift_1OZT_H46R_A": f"{shifts_1ozt[mpos]:.2f}" if mpos in shifts_1ozt else "NA",
            "biophysical_hypothesis_class": "ENGINEERED_CONSTRUCT_SUBSTITUTION",
            "clinical_context": "Engineered in PDB 23WU (SOD1MM) to enforce apo disulfide-free monomeric SOD1 state",
        })

    fp3 = BASE_DIR / "sod1_variant_contact_audit.csv"
    with fp3.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(var_rows[0].keys()))
        w.writeheader()
        w.writerows(var_rows)
    print(f"  Wrote {fp3.name} ({len(var_rows)} rows)")

    # Print key variant audit table for immediate inspection
    print("\n=== ALS PATHOGENIC VARIANT CONTACT AUDIT SUMMARY ===")
    for vr in var_rows:
        print(
            f"  {vr['variant_mature']:16s} | CV={vr['clinvar_variation_id']:9s} | "
            f"23WU_BSA={vr['bsa_23WU_NCS1_A2']:6s}/{vr['bsa_23WU_NCS2_A2']:6s} Å² | "
            f"d_min={vr['min_dist_23WU_NCS1_A']:5s} Å | 2C9V_BSA={vr['bsa_2C9V_WT_dimer_A2']:6s} | "
            f"7VZF={vr['in_7VZF_WT_fibril_core']:5s} | 8IHV={vr['in_8IHV_H46R_fibril_core']:5s} | {vr['biophysical_hypothesis_class']}"
        )

    print("\n=== TOP 23WU_A_C SOD1 EPITOPE RESIDUES (by BSA) ===")
    for r in sorted(rows_23wu_ac, key=lambda x: -x["bsa_A2"]):
        in_dim = "DIMER" if r["resnum"] in set_2c9v else "     "
        in_fib = "7VZF" if r["resnum"] in ordered_7vzf else "    "
        in_h46 = "8IHV" if r["resnum"] in ordered_8ihv else "    "
        print(
            f"  {r['aa1']}{r['resnum']:<3d} ({r['resname']}) | BSA_NCS1={r['bsa_A2']:6.2f} Å² | "
            f"BSA_NCS2={map_bd.get(r['resnum'], {}).get('bsa_A2', 0.0):6.2f} | "
            f"d={r['min_dist_A']:4.2f} Å | hc={r['heavy_atom_contacts_4A']:2d} | pol={r['candidate_polar_contacts_3p5A']} | "
            f"salt={r['salt_bridges_4A']} | {in_dim} {in_fib} {in_h46} | {r['partner_contacts']}"
        )


if __name__ == "__main__":
    main()
