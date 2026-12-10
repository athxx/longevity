"""Phase 5: cheminformatics on the analysis structures (RDKit).

Input: ``compound_structures`` rows whose ``structure_status`` is usable (single_component /
salt_parent / reviewed) - nothing else is ever computed on.

Tables:
* ``compound_descriptors`` - RDKit descriptors per compound (molecular weight, Crippen cLogP,
  TPSA, H-bond donors / acceptors, rotatable bonds, rings, Fsp3, formal charge, Murcko scaffold)
  next to PubChem's own computed values (XLogP3, TPSA, H-bond counts) for the cross-check.
* ``compound_similarity`` - for every compound its 10 nearest neighbours by Tanimoto
  similarity of Morgan fingerprints (radius 2, 2048 bits).
* ``chemical_space`` - 2-D principal-component projection of standardised descriptors.

Evidence level: everything here is **computed** from a 2-D structure. cLogP / XLogP3 / TPSA are
**estimates** from different algorithms, not measurements; "similar structure" is a computed
fact, while "similar structure -> similar biological effect" is only a **hypothesis**
(the similarity principle has many exceptions). The chemical-space map is a map of structures,
not of activity.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd
import rdkit
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors

from longevity_lab.structures import USABLE
from longevity_lab.validate import CheckResult

RDLogger.DisableLog("rdApp.*")

FP_RADIUS, FP_BITS, N_NEIGHBOURS = 2, 2048, 10
PCA_FEATURES = ["mol_wt", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds", "rings",
                "aromatic_rings", "fraction_csp3", "heavy_atoms"]
SCHEMAS: dict[str, dict[str, str]] = {
    "compound_descriptors": {
        "compound_key": "string", "compound_name": "string", "analysis_cid": "Int64",
        "structure_status": "string", "parse_ok": "boolean", "rdkit_smiles": "string",
        "rdkit_formula": "string", "pubchem_formula": "string", "formula_matches": "boolean",
        "mol_wt": "Float64", "exact_mass": "Float64", "clogp": "Float64", "tpsa": "Float64",
        "tpsa_with_sp": "Float64",
        "hbd": "Int64", "hba": "Int64", "rotatable_bonds": "Int64", "rings": "Int64",
        "aromatic_rings": "Int64", "heavy_atoms": "Int64", "fraction_csp3": "Float64",
        "formal_charge": "Int64", "murcko_scaffold": "string", "lipinski_violations": "Int64",
        "pubchem_xlogp": "Float64", "pubchem_tpsa": "Float64", "pubchem_hbd": "Int64",
        "pubchem_hba": "Int64", "pubchem_rotatable_bonds": "Int64",
        "pubchem_exact_mass": "Float64", "rdkit_version": "string"},
    "compound_similarity": {
        "compound_key": "string", "compound_name": "string", "rank": "Int64",
        "neighbour_key": "string", "neighbour_name": "string", "tanimoto": "Float64",
        "same_scaffold": "boolean"},
    "chemical_space": {
        "compound_key": "string", "compound_name": "string", "pc1": "Float64",
        "pc2": "Float64"},
}


def conform(table: str, df: pd.DataFrame | None) -> pd.DataFrame:
    schema = SCHEMAS[table]
    out = (pd.DataFrame({c: pd.Series(dtype=t) for c, t in schema.items()})
           if df is None or df.empty else df.copy())
    for c, t in schema.items():
        if c not in out:
            out[c] = pd.Series(pd.NA, index=out.index, dtype=t)
        out[c] = out[c].astype(t)
    return out[list(schema)]


def descriptors(mol: Chem.Mol) -> dict[str, Any]:
    mw, clogp = Descriptors.MolWt(mol), Crippen.MolLogP(mol)
    hbd, hba = Lipinski.NumHDonors(mol), Lipinski.NumHAcceptors(mol)
    scaffold = murcko_scaffold(mol)
    return {
        "rdkit_smiles": Chem.MolToSmiles(mol),
        "rdkit_formula": rdMolDescriptors.CalcMolFormula(mol),
        "mol_wt": mw, "exact_mass": Descriptors.ExactMolWt(mol), "clogp": clogp,
        # TPSA after Ertl (N, O only - RDKit default); PubChem's Cactvs value also counts S, P
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "tpsa_with_sp": rdMolDescriptors.CalcTPSA(mol, includeSandP=True), "hbd": hbd, "hba": hba,
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "fraction_csp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "formal_charge": Chem.GetFormalCharge(mol), "murcko_scaffold": scaffold,
        # Lipinski's rule of five: an empirical rule for oral drugs, NOT a measure of activity
        "lipinski_violations": int(mw > 500) + int(clogp > 5) + int(hbd > 5) + int(hba > 10),
    }


def murcko_scaffold(mol: Chem.Mol) -> str | None:
    """Bemis-Murcko scaffold (ring systems + linkers; atoms double-bonded to them kept, as in
    RDKit's MurckoScaffold). Implemented by iterative pruning because RDKit 2026.09.3's
    MurckoDecompose raises 'bad any cast'. None for acyclic molecules."""
    if not mol.GetRingInfo().NumRings():
        return None
    rw = Chem.RWMol(Chem.RemoveHs(mol))
    Chem.Kekulize(rw, clearAromaticFlags=True)
    while True:
        drop = []
        for a in rw.GetAtoms():
            if a.IsInRing() or a.GetDegree() > 1:
                continue
            b = a.GetBonds()[0] if a.GetDegree() == 1 else None
            other = b.GetOtherAtom(a) if b is not None else None
            # keep exocyclic / exo-linker double bonds (e.g. ring C=O)
            if (b is not None and b.GetBondType() == Chem.BondType.DOUBLE
                    and (other.IsInRing() or other.GetDegree() > 2)):
                continue
            drop.append(a.GetIdx())
        if not drop:
            break
        for i in sorted(drop, reverse=True):
            rw.RemoveAtom(i)
    for a in rw.GetAtoms():
        a.SetNoImplicit(False)
        a.SetNumExplicitHs(0)
        a.SetFormalCharge(a.GetFormalCharge())
    try:
        out = rw.GetMol()
        Chem.SanitizeMol(out)
        return Chem.MolToSmiles(out)
    except (ValueError, RuntimeError, Chem.rdchem.MolSanitizeException):
        return None


def _formula_key(f: str | None) -> str | None:
    """'C23H30NO3+' and 'C23H30NO3+' compare equal; PubChem writes charges like '+' / '-2'."""
    if not isinstance(f, str):
        return None
    return f.replace("+1", "+").replace("-1", "-")


def _pca(x: np.ndarray) -> np.ndarray:
    z = (x - x.mean(axis=0)) / np.where(x.std(axis=0) > 0, x.std(axis=0), 1)
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    return u[:, :2] * s[:2]


@dataclass
class Chemistry:
    tables: dict[str, pd.DataFrame]
    results: list[CheckResult] = field(default_factory=list)
    snapshots: list[dict[str, Any]] = field(default_factory=list)


def compute(structures: pd.DataFrame, pubchem_props: dict[int, dict] | None = None) -> Chemistry:
    pubchem_props = pubchem_props or {}
    use = structures[structures["structure_status"].isin(USABLE)
                     & structures["analysis_smiles"].notna()]
    rows, mols = [], {}
    for r in use.itertuples():
        mol = Chem.MolFromSmiles(r.analysis_smiles)
        cid = int(r.analysis_cid) if pd.notna(r.analysis_cid) else None
        p = pubchem_props.get(cid, {}) if cid is not None else {}
        row = {"compound_key": r.compound_key, "compound_name": r.compound_name,
               "analysis_cid": cid, "structure_status": r.structure_status,
               "parse_ok": mol is not None, "pubchem_formula": r.analysis_formula,
               "pubchem_xlogp": p.get("XLogP"), "pubchem_tpsa": p.get("TPSA"),
               "pubchem_hbd": p.get("HBondDonorCount"), "pubchem_hba": p.get("HBondAcceptorCount"),
               "pubchem_rotatable_bonds": p.get("RotatableBondCount"),
               "pubchem_exact_mass": float(p["ExactMass"]) if p.get("ExactMass") else None,
               "rdkit_version": rdkit.__version__}
        if mol is not None:
            row |= descriptors(mol)
            row["formula_matches"] = (_formula_key(row["rdkit_formula"])
                                      == _formula_key(r.analysis_formula))
            mols[r.compound_key] = mol
        rows.append(row)
    desc = conform("compound_descriptors", pd.DataFrame(rows))

    # similarity: Morgan fingerprints, all pairs (~10^3 compounds -> fine in memory)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=FP_RADIUS, fpSize=FP_BITS)
    keys = list(mols)
    fps = [gen.GetFingerprint(mols[k]) for k in keys]
    name = dict(zip(desc["compound_key"], desc["compound_name"], strict=True))
    scaf = dict(zip(desc["compound_key"], desc["murcko_scaffold"], strict=True))
    sim_rows = []
    for i, k in enumerate(keys):
        sims = np.array(DataStructs.BulkTanimotoSimilarity(fps[i], fps))
        sims[i] = -1
        order = [j for j in np.argsort(-sims, kind="stable") if j != i][:N_NEIGHBOURS]
        for rank, j in enumerate(order, start=1):
            n = keys[j]
            sim_rows.append({"compound_key": k, "compound_name": name[k], "rank": rank,
                             "neighbour_key": n, "neighbour_name": name[n],
                             "tanimoto": float(sims[j]),
                             "same_scaffold": isinstance(scaf[k], str) and scaf[k] == scaf[n]})
    sim = conform("compound_similarity", pd.DataFrame(sim_rows))

    ok = desc[desc["parse_ok"].fillna(False).astype(bool)]
    space = None
    if len(ok) >= 3:
        x = ok[PCA_FEATURES].astype(float).to_numpy()
        pc = _pca(x)
        space = pd.DataFrame({"compound_key": ok["compound_key"].values,
                              "compound_name": ok["compound_name"].values,
                              "pc1": pc[:, 0], "pc2": pc[:, 1]})
    space = conform("chemical_space", space)
    return Chemistry({"compound_descriptors": desc, "compound_similarity": sim,
                      "chemical_space": space}, checks(desc, sim))


def checks(desc: pd.DataFrame, sim: pd.DataFrame) -> list[CheckResult]:
    res = []
    bad = desc[~desc["parse_ok"].fillna(False).astype(bool)]
    res.append(CheckResult(
        "chemistry.parse", "error", bad.empty,
        f"RDKit parsed all {len(desc)} analysis structures (RDKit {rdkit.__version__})"
        if bad.empty else f"{len(bad)} analysis SMILES could not be parsed: "
        + ", ".join(bad["compound_name"].head(10)), len(bad)))
    ok = desc[desc["parse_ok"].fillna(False).astype(bool)]
    fm = ok[~ok["formula_matches"].fillna(False).astype(bool)]
    res.append(CheckResult(
        "chemistry.formula", "warning", fm.empty,
        "RDKit molecular formula = PubChem formula for every structure" if fm.empty else
        f"{len(fm)} formula(s) differ between RDKit and PubChem: "
        + ", ".join(f"{r.compound_name} ({r.rdkit_formula} vs {r.pubchem_formula})"
                    for r in fm.head(8).itertuples()), len(fm)))
    msg = []
    t = ok.dropna(subset=["tpsa", "pubchem_tpsa"])
    if len(t):
        d = (t["tpsa"].astype(float) - t["pubchem_tpsa"].astype(float)).abs()
        d2 = (t["tpsa_with_sp"].astype(float) - t["pubchem_tpsa"].astype(float)).abs()
        msg.append(f"TPSA: {int((d <= 1).sum())}/{len(t)} within 1 Å² of PubChem with the "
                   f"N/O-only definition, {int((d2 <= 1).sum())}/{len(t)} when S and P are "
                   f"counted as PubChem does (median |diff| {d2.median():.2f})")
    x = ok.dropna(subset=["clogp", "pubchem_xlogp"])
    if len(x) > 2:
        r = float(np.corrcoef(x["clogp"].astype(float), x["pubchem_xlogp"].astype(float))[0, 1])
        d = (x["clogp"].astype(float) - x["pubchem_xlogp"].astype(float)).abs()
        msg.append(f"cLogP (Crippen) vs XLogP3: r = {r:.2f}, median |diff| {d.median():.2f} "
                   f"(different algorithms; n = {len(x)})")
    for a, b, label in (("hbd", "pubchem_hbd", "H-bond donors"),
                        ("hba", "pubchem_hba", "H-bond acceptors"),
                        ("rotatable_bonds", "pubchem_rotatable_bonds", "rotatable bonds")):
        h = ok.dropna(subset=[a, b])
        if len(h):
            msg.append(f"{label}: {int((h[a] == h[b]).sum())}/{len(h)} equal")
    res.append(CheckResult(
        "chemistry.pubchem_agreement", "info", True,
        "RDKit vs PubChem computed values - " + "; ".join(msg) if msg else
        "PubChem computed descriptors not fetched (run `longevity-lab fetch-descriptors`)"))
    res.append(CheckResult(
        "chemistry.similarity", "info", True,
        f"{sim['compound_key'].nunique()} compounds with {N_NEIGHBOURS} nearest neighbours "
        f"(Morgan r={FP_RADIUS}, {FP_BITS} bits); {int((sim['tanimoto'] >= 0.7).sum())} "
        "neighbour pairs with Tanimoto >= 0.7"))
    return res


def load(struct_tables: dict[str, pd.DataFrame], struct_snapshots: list[dict]) -> Chemistry:
    """PubChem computed descriptors come from the pubchem_descriptors snapshot derived from the
    pubchem_structure snapshot this build uses (provenance chain)."""
    import json

    from longevity_lab.annotations import _pick
    from longevity_lab.provenance import read_manifest
    from longevity_lab.sources import pubchem_descriptors, pubchem_structure

    cs = struct_tables["compound_structures"]
    if cs.empty:
        return Chemistry({t: conform(t, None) for t in SCHEMAS}, [])
    res: list[CheckResult] = []
    ps_id = next((s["snapshot_id"] for s in struct_snapshots
                  if s["source"] == pubchem_structure.SOURCE), None)
    d = _pick(pubchem_descriptors.SOURCE, pubchem_structure.SOURCE, ps_id, res) \
        if ps_id else None
    props, snaps = None, []
    if d is not None:
        props = pubchem_descriptors.parse(d)
        snaps.append({"source": pubchem_descriptors.SOURCE, "snapshot_id": d.name,
                      "manifest_json": json.dumps(read_manifest(d), ensure_ascii=False)})
    out = compute(cs, props)
    out.results = res + out.results
    out.snapshots = snaps
    return out
