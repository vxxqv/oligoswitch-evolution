#!/usr/bin/env python3
"""Execute topology, indel, functional, latent-state, and stability analyses."""

from __future__ import annotations

import csv
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from oligoswitch.assembly_graphs import build_assembly_graph, graph_edit_distance, topology_features
from oligoswitch.ctmc_inference import stepwise_template, transition_matrix
from oligoswitch.indels import pairwise_indel_blocks
from oligoswitch.latent_state import TreeNode, one_hot, prune_tree, simulate_noisy_tip_evidence
from oligoswitch.pdbio import atoms_by_chain, ca_trace, parse_pdb
from oligoswitch.prospective import freeze_prediction_bundle, reveal_audit
from oligoswitch.solution_evidence import combine_independent_channels, evidence_vector, grouped_structure_vector
from oligoswitch.symmetry import classify_symmetry, transition_mechanism


OUT = ROOT / "results" / "next_steps"
FIG = ROOT / "figures" / "main"
SNAP = ROOT / "figures" / "data_snapshots"
BLUE = "#236B94"
ORANGE = "#D26A26"
GOLD = "#D9A128"
DARK = "#25313D"
GRID = "#D8E1E8"


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    options = [
        Path("C:/Windows/Fonts/arialbd.ttf" if bold else "C:/Windows/Fonts/arial.ttf"),
        Path("C:/Windows/Fonts/calibrib.ttf" if bold else "C:/Windows/Fonts/calibri.ttf"),
    ]
    for path in options:
        if path.exists():
            return ImageFont.truetype(str(path), size)
    return ImageFont.load_default()


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def manifest_rows() -> list[dict[str, str]]:
    with (ROOT / "data" / "manifests" / "natural_structures.csv").open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def topology_analysis() -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    rows = []
    graphs = {}
    strict_graphs = {}
    for record in manifest_rows():
        pdb = record["pdb_id"]
        atoms = parse_pdb(ROOT / "data" / "raw" / f"{pdb}-assembly1.pdb")
        graph = build_assembly_graph(atoms)
        strict_graph = build_assembly_graph(atoms, minimum_residue_contacts=10)
        graphs[pdb] = graph
        strict_graphs[pdb] = strict_graph
        call = classify_symmetry(graph)
        strict_call = classify_symmetry(strict_graph)
        values = topology_features(graph)
        strict_values = topology_features(strict_graph)
        rows.append({
            "family": record["family_id"], "pdb_id": pdb, "state": record["expected_state"],
            **values, "degree_sequence": ";".join(map(str, graph.degree_sequence())),
            "topology_class": call.topology_class, "point_group_proxy": call.point_group_proxy,
            "symmetry_confidence": call.confidence, "symmetry_rationale": call.rationale,
            "strict_edge_count": strict_values["edge_count"], "strict_cycle_rank": strict_values["cycle_rank"],
            "strict_topology_class": strict_call.topology_class, "strict_point_group_proxy": strict_call.point_group_proxy,
            "topology_stable_at_10_contacts": call.topology_class == strict_call.topology_class,
        })
    comparisons = [
        ("PyrR", "1A3C", "1NON"), ("PyrR", "1A3C", "1W30"),
        ("TIM", "1TIM", "1B9B"), ("TIM", "1HTI", "1B9B"),
        ("TIM", "4TIM", "1B9B"), ("TIM", "5TIM", "1B9B"),
        ("MAT", "5T8T", "5H9U"),
        ("TRAP", "3ZTE", "3ZZL"),
        ("citrate synthase", "8QWB", "8QZP"),
    ]
    contrasts = []
    for family, first, second in comparisons:
        contrasts.append({
            "family": family, "reference": first, "mobile": second,
            "graph_edit_distance": graph_edit_distance(graphs[first], graphs[second]),
            "strict_graph_edit_distance": graph_edit_distance(strict_graphs[first], strict_graphs[second]),
            "mechanism": transition_mechanism(graphs[first], graphs[second]),
            "strict_mechanism": transition_mechanism(strict_graphs[first], strict_graphs[second]),
            "reference_hash": graphs[first].canonical_hash(), "mobile_hash": graphs[second].canonical_hash(),
        })
    return rows, contrasts


def natural_indel_analysis() -> list[dict[str, object]]:
    structures = {}
    families = {}
    for record in manifest_rows():
        pdb = record["pdb_id"]
        atoms = parse_pdb(ROOT / "data" / "raw" / f"{pdb}-assembly1.pdb")
        chain = sorted(atoms_by_chain(atoms))[0]
        sequence, _, _ = ca_trace(atoms, chain)
        structures[pdb] = sequence
        families[pdb] = record["family_id"]
    pairs = [("1A3C", "1NON"), ("1A3C", "1W30"), ("1TIM", "1B9B"), ("1HTI", "1B9B"), ("4TIM", "1B9B"), ("5TIM", "1B9B"), ("5T8T", "5H9U"), ("3ZTE", "3ZZL"), ("8QWB", "8QZP")]
    rows = []
    for first, second in pairs:
        for index, event in enumerate(pairwise_indel_blocks(structures[first], structures[second]), 1):
            rows.append({"family": families[first], "reference": first, "mobile": second, "event_id": index, **event})
    return rows


def ligand_proximity_analysis() -> list[dict[str, object]]:
    rows = []
    ignored = {"HOH", "WAT", "DOD", "SO4", "PO4", "CL", "NA", "MG", "CA"}
    for record in manifest_rows():
        pdb = record["pdb_id"]
        path = ROOT / "data" / "raw" / f"{pdb}-assembly1.pdb"
        protein = parse_pdb(path)
        ligand_atoms = []
        for line in path.read_text(encoding="ascii", errors="replace").splitlines():
            if not line.startswith("HETATM"):
                continue
            residue = line[17:20].strip().upper()
            element = line[76:78].strip().upper()
            if residue in ignored or element == "H":
                continue
            ligand_atoms.append((residue, np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]), line[21:22].strip() or "_"))
        graph = build_assembly_graph(protein)
        interface_chains = {(edge.chain_a, edge.chain_b) for edge in graph.edges}
        interface_residues = set()
        grouped = atoms_by_chain(protein)
        for chain_a, chain_b in interface_chains:
            xyz_b = np.vstack([atom.coordinate for atom in grouped[chain_b]])
            for atom in grouped[chain_a]:
                if np.min(np.linalg.norm(xyz_b - atom.coordinate, axis=1)) <= 5.0:
                    interface_residues.add(atom.residue_key)
        for residue_key in sorted(interface_residues):
            residue_atoms = [atom for atom in protein if atom.residue_key == residue_key]
            if not ligand_atoms or not residue_atoms:
                continue
            best = min((float(np.linalg.norm(atom.coordinate - coord)), ligand, ligand_chain) for atom in residue_atoms for ligand, coord, ligand_chain in ligand_atoms)
            rows.append({
                "family": record["family_id"], "pdb_id": pdb, "protein_chain": residue_key[0],
                "protein_residue": residue_key[1], "ligand": best[1], "ligand_chain": best[2],
                "minimum_distance_angstrom": best[0], "within_8A": best[0] <= 8.0,
                "intersubunit_context": best[2] != residue_key[0],
            })
    return rows


def balanced_tree(names: list[str], length: float = 0.35) -> TreeNode:
    level = [TreeNode(name) for name in names]
    counter = 0
    while len(level) > 1:
        next_level = []
        for i in range(0, len(level), 2):
            counter += 1
            next_level.append(TreeNode(f"n{counter}", ((level[i], length), (level[i + 1], length))))
        level = next_level
    return TreeNode("root", level[0].children)


def simulate_tree_states(tree: TreeNode, q: np.ndarray, rng: np.random.Generator) -> dict[str, int]:
    """Simulate a four-state CTMC down a rooted tree and return tip states."""
    root_state = int(rng.integers(0, q.shape[0]))
    tips: dict[str, int] = {}

    def descend(node: TreeNode, state: int) -> None:
        if not node.children:
            tips[node.name] = state
            return
        for child, branch_length in node.children:
            probabilities = transition_matrix(q, branch_length)[state]
            child_state = int(rng.choice(q.shape[0], p=probabilities))
            descend(child, child_state)

    descend(tree, root_state)
    return tips


def latent_validation() -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    names = [f"tip{i:02d}" for i in range(16)]
    tree = balanced_tree(names)
    q_template = stepwise_template()
    generating_scale = 0.55
    q = q_template * generating_scale
    rng = np.random.default_rng(20260828)
    fit_rows = []
    grid = np.geomspace(0.08, 1.8, 45)
    for replicate in range(60):
        true_states = simulate_tree_states(tree, q, rng)
        soft = simulate_noisy_tip_evidence(true_states, reliability=0.78, seed=replicate + 100)
        hard = {name: one_hot(int(np.argmax(vector))) for name, vector in soft.items()}
        for model, evidence in (("hard", hard), ("soft", soft)):
            likelihoods = [prune_tree(tree, q_template * scale, evidence).log_likelihood for scale in grid]
            best = int(np.argmax(likelihoods))
            fit_rows.append({
                "replicate": replicate, "model": model, "fitted_scale": float(grid[best]),
                "absolute_scale_error": abs(float(grid[best]) - generating_scale),
                "log_likelihood": float(likelihoods[best]), "generating_scale": generating_scale,
            })

    stability = []
    structure_state, solution_state = "D", "T"
    for rs in np.linspace(0.52, 0.98, 13):
        for rl in np.linspace(0.52, 0.98, 13):
            structure = grouped_structure_vector([evidence_vector(structure_state, "moderate"), evidence_vector(structure_state, "high")])
            structure = np.full(4, (1-rs)/3); structure[1] = rs
            solution = np.full(4, (1-rl)/3); solution[2] = rl
            combined = combine_independent_channels([structure, solution])
            stability.append({
                "structure_reliability": float(rs), "solution_reliability": float(rl),
                "posterior_M": float(combined[0]), "posterior_D": float(combined[1]),
                "posterior_T": float(combined[2]), "posterior_H": float(combined[3]),
                "maximum_state": ("M", "D", "T", "H")[int(np.argmax(combined))],
                "posterior_entropy_bits": float(-np.sum(combined * np.log2(np.maximum(combined, 1e-300)))),
            })
    return fit_rows, stability


def prospective_demo() -> dict[str, object]:
    path = OUT / "prospective" / "frozen_predictions.json"
    predictions = {f"future_family_{i}": {"state": state, "probability": probability} for i, (state, probability) in enumerate((("D", .81), ("T", .73), ("M", .69), ("H", .77)), 1)}
    bundle = freeze_prediction_bundle(path, {"features": ["topology", "geometry", "indel", "function"], "threshold": 0.5}, predictions, "validation-build-20260828")
    labels = {"future_family_1": {"state": "D"}, "future_family_2": {"state": "T"}}
    audit = reveal_audit(bundle, labels)
    (OUT / "prospective" / "reveal_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    return audit


def panel(draw, box, label, title):
    x0, y0, x1, y1 = box
    draw.rounded_rectangle(box, radius=18, fill="#FFFFFF", outline="#B9C7D2", width=2)
    draw.text((x0 + 18, y0 + 14), label, font=font(25, True), fill=DARK)
    draw.text((x0 + 55, y0 + 16), title, font=font(22, True), fill=DARK)


def bars(draw, box, labels, values, colors):
    x0, y0, x1, y1 = box
    maximum = max(values) if values else 1
    width = (x1 - x0) / max(len(values), 1)
    for i, (label, value, color) in enumerate(zip(labels, values, colors)):
        bx0 = x0 + i * width + width * .18
        bx1 = x0 + (i + 1) * width - width * .18
        by1 = y1 - 35
        by0 = by1 - (y1 - y0 - 60) * value / max(maximum, 1e-12)
        draw.rectangle((bx0, by0, bx1, by1), fill=color)
        draw.text((bx0, by0 - 25), f"{value:.2f}", font=font(15, True), fill=DARK)
        draw.text((bx0, by1 + 8), label, font=font(14), fill=DARK)


def make_figure_topology(topology, contrasts, indels, ligand):
    image = Image.new("RGB", (2400, 1800), "#F4F7F9")
    draw = ImageDraw.Draw(image)
    draw.text((80, 45), "Natural assembly topology, indels, and functional context", font=font(44, True), fill=DARK)
    draw.text((80, 102), f"Coordinate-derived analyses of {len(topology)} deposited biological assemblies across five families", font=font(23), fill="#52616B")
    boxes = [(70,160,1165,850),(1235,160,2330,850),(70,920,1165,1720),(1235,920,2330,1720)]
    for box,label,title in zip(boxes,"ABCD",["Whole-assembly interface graphs","Topology-aware transition contrasts","Natural pairwise indel blocks","Ligand proximity of interface residues"]): panel(draw,box,label,title)
    grouped_topology = {}
    for row in topology:
        grouped_topology.setdefault(row["family"], []).append(row)
    short_family = {"pyrR":"PyrR", "triosephosphate_isomerase":"TIM", "methionine_adenosyltransferase":"MAT", "tryptophan_attenuation_protein":"TRAP", "citrate_synthase":"CS"}
    for i,(family,family_rows) in enumerate(grouped_topology.items()):
        y=245+i*105
        draw.text((110,y),short_family.get(family,family),font=font(21,True),fill=BLUE if i%2==0 else ORANGE)
        state_text="  |  ".join(f"{row['pdb_id']} {int(row['node_count'])}-mer {row['strict_point_group_proxy']}" for row in family_rows)
        draw.text((230,y),state_text,font=font(17),fill=DARK)
        node_counts=[int(row["node_count"]) for row in family_rows]
        draw.text((230,y+38),f"observed chain counts: {min(node_counts)} to {max(node_counts)}",font=font(16),fill="#52616B")
    for i,row in enumerate(contrasts):
        y=235+i*62
        draw.text((1275,y),f"{row['reference']} -> {row['mobile']}",font=font(20,True),fill=BLUE if row["family"]=="PyrR" else ORANGE)
        draw.text((1510,y),f"edit {row['graph_edit_distance']:.2f}",font=font(18),fill=DARK)
        draw.text((1710,y),str(row["mechanism"]),font=font(17),fill="#52616B")
    counts={}
    for row in indels: counts[row["family"]]=counts.get(row["family"],0)+1
    count_labels=[short_family.get(name,name) for name in counts]
    bars(draw,(150,1040,1080,1590),count_labels,list(counts.values()),[BLUE,ORANGE,GOLD,"#65727E","#57A773"])
    ligand_counts={}
    for row in ligand:
        if row["within_8A"]: ligand_counts[row["pdb_id"]]=ligand_counts.get(row["pdb_id"],0)+1
    labels=list(ligand_counts); vals=list(ligand_counts.values())
    bars(draw,(1310,1040,2250,1590),labels,vals,[BLUE if x.startswith("1A") or x in {"1NON","1W30"} else ORANGE for x in labels])
    draw.text((85,1750),"Interface graphs preserve secondary contacts that strongest-pair analysis discards. Indel and ligand panels are descriptive natural-pilot outputs.",font=font(18),fill="#52616B")
    path=FIG/"fig11_natural_topology_indel_function.png"; image.save(path,dpi=(600,600)); return path


def make_figure_latent(fits, stability, audit):
    image=Image.new("RGB",(2400,1800),"#F4F7F9"); draw=ImageDraw.Draw(image)
    draw.text((80,45),"Latent oligomeric-state inference and evidence robustness",font=font(44,True),fill=DARK)
    draw.text((80,102),"Soft tip likelihoods, reliability surfaces, and prereveal hashing address label uncertainty directly",font=font(23),fill="#52616B")
    boxes=[(70,160,1165,850),(1235,160,2330,850),(70,920,1165,1720),(1235,920,2330,1720)]
    for box,label,title in zip(boxes,"ABCD",["Generative model and pruning recursion","Rate-scale recovery under noisy labels","Structure-solution stability surface","Prospective freeze and reveal audit"]): panel(draw,box,label,title)
    draw.text((150,280),"P(t) = exp(tQ)",font=font(35,True),fill=BLUE)
    draw.text((150,380),"L_v(s) = product_c sum_s' P_ss'(t_c) L_c(s')",font=font(28),fill=DARK)
    draw.text((150,500),"hard labels: one-hot L_i(s)",font=font(23),fill="#52616B")
    draw.text((150,555),"soft labels: curated evidence vector",font=font(23),fill="#52616B")
    draw.text((150,610),"latent sources: emission likelihood product",font=font(23),fill="#52616B")
    hard=np.mean([r["absolute_scale_error"] for r in fits if r["model"]=="hard"])
    soft=np.mean([r["absolute_scale_error"] for r in fits if r["model"]=="soft"])
    bars(draw,(1390,300,2180,730),["hard","soft"],[hard,soft],["#65727E",BLUE])
    x0,y0,x1,y1=160,1060,1050,1580
    matrix={(round(r["structure_reliability"],4),round(r["solution_reliability"],4)):r for r in stability}
    levels=sorted({round(r["structure_reliability"],4) for r in stability})
    cell_x=(x1-x0)/len(levels)
    cell_y=(y1-y0)/len(levels)
    state_color={"M":"#BCCBD6","D":BLUE,"T":ORANGE,"H":GOLD}
    for i,rs in enumerate(levels):
        for j,rl in enumerate(levels):
            row=matrix[(rs,rl)]
            draw.rectangle((x0+i*cell_x,y1-(j+1)*cell_y,x0+(i+1)*cell_x,y1-j*cell_y),fill=state_color[row["maximum_state"]])
    draw.text((x0,1600),"structure reliability ->",font=font(18,True),fill=DARK)
    draw.text((75,1280),"solution\nreliability",font=font(18,True),fill=DARK)
    for index, state in enumerate(("M", "D", "T", "H")):
        lx = 650 + index*105
        draw.rectangle((lx,1600,lx+22,1622),fill=state_color[state])
        draw.text((lx+30,1598),state,font=font(16,True),fill=DARK)
    draw.text((1310,1070),f"bundle hash verified: {audit['bundle_hash_verified']}",font=font(27,True),fill=BLUE)
    draw.text((1310,1150),f"revealed families: {audit['shared_families']}",font=font(24),fill=DARK)
    draw.text((1310,1215),f"predictions still blinded: {len(audit['unrevealed_predictions'])}",font=font(24),fill=DARK)
    draw.text((1310,1320),"A prereveal hash makes post hoc label leakage detectable.",font=font(21),fill="#52616B")
    draw.text((85,1750),"The stability surface is a sensitivity analysis, not a learned emission model. Independent solution evidence can overturn correlated structure-only labels.",font=font(18),fill="#52616B")
    path=FIG/"fig12_latent_state_robustness.png"; image.save(path,dpi=(600,600)); return path


def copy_snapshot(name: str, files: list[Path]) -> None:
    directory=SNAP/name; directory.mkdir(parents=True,exist_ok=True)
    manifest=[]
    for source in files:
        target=directory/source.name
        target.write_bytes(source.read_bytes())
        manifest.append({"file":source.name,"bytes":target.stat().st_size})
    (directory/"manifest.json").write_text(json.dumps({"generated_utc":datetime.now(timezone.utc).isoformat(),"files":manifest},indent=2),encoding="utf-8")


def main():
    OUT.mkdir(parents=True,exist_ok=True); FIG.mkdir(parents=True,exist_ok=True)
    topology,contrasts=topology_analysis(); indels=natural_indel_analysis(); ligand=ligand_proximity_analysis(); fits,stability=latent_validation(); audit=prospective_demo()
    hard_errors=np.array([r["absolute_scale_error"] for r in fits if r["model"]=="hard"],dtype=float)
    soft_errors=np.array([r["absolute_scale_error"] for r in fits if r["model"]=="soft"],dtype=float)
    paired_improvement=hard_errors-soft_errors
    bootstrap_rng=np.random.default_rng(20260828)
    bootstrap_means=np.array([paired_improvement[bootstrap_rng.integers(0,len(paired_improvement),len(paired_improvement))].mean() for _ in range(10000)])
    bootstrap_rows=[{"draw":i+1,"mean_absolute_error_improvement":float(value)} for i,value in enumerate(bootstrap_means)]
    paths=[]
    for name,rows in [("assembly_topology.tsv",topology),("topology_contrasts.tsv",contrasts),("natural_indel_events.tsv",indels),("interface_ligand_proximity.tsv",ligand),("latent_validation.tsv",fits),("evidence_stability_surface.tsv",stability)]:
        path=OUT/name; write_csv(path,rows); paths.append(path)
    bootstrap_path=OUT/"latent_paired_improvement_bootstrap.tsv"; write_csv(bootstrap_path,bootstrap_rows); paths.append(bootstrap_path)
    fig1=make_figure_topology(topology,contrasts,indels,ligand); fig2=make_figure_latent(fits,stability,audit)
    summary={
        "assemblies":len(topology),"topology_contrasts":len(contrasts),"natural_pairwise_indel_blocks":len(indels),
        "interface_ligand_pairs":len(ligand),"interface_residues_within_8A_of_ligand":sum(bool(r["within_8A"]) for r in ligand),
        "latent_validation_replicates":len({r["replicate"] for r in fits}),
        "mean_hard_scale_error":float(np.mean([r["absolute_scale_error"] for r in fits if r["model"]=="hard"])),
        "mean_soft_scale_error":float(np.mean([r["absolute_scale_error"] for r in fits if r["model"]=="soft"])),
        "mean_paired_error_reduction":float(paired_improvement.mean()),
        "paired_error_reduction_bootstrap_95CI":[float(np.quantile(bootstrap_means,.025)),float(np.quantile(bootstrap_means,.975))],
        "fraction_replicates_soft_error_lower":float(np.mean(soft_errors<hard_errors)),
        "assemblies_topology_stable_at_3_vs_10_contact_thresholds":sum(bool(r["topology_stable_at_10_contacts"]) for r in topology),
        "interpretation":"Coordinate-derived natural-pilot results are separated from controlled latent-model validation and prospective infrastructure tests.",
    }
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    copy_snapshot("fig11_natural_topology_indel_function",paths[:4]); copy_snapshot("fig12_latent_state_robustness",paths[4:]+[OUT/"summary.json"])
    print(json.dumps(summary,indent=2)); print(fig1); print(fig2)


if __name__=="__main__": main()
