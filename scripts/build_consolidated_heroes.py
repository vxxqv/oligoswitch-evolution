#!/usr/bin/env python3
"""Build manuscript-level hero figures from independently frozen analysis panels."""

from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures" / "main"
OUT = FIG / "consolidated"
INK = "#25313D"
BG = "#F4F7F9"


def font(size: int):
    for path in (Path("C:/Windows/Fonts/arialbd.ttf"), Path("C:/Windows/Fonts/calibrib.ttf")):
        if path.exists():
            return ImageFont.truetype(str(path), size)
    return ImageFont.load_default()


def stack(name: str, title: str, sources: list[str]) -> Path:
    images = [Image.open(FIG / source).convert("RGB") for source in sources]
    width = max(image.width for image in images)
    resized = []
    for image in images:
        if image.width != width:
            height = round(image.height * width / image.width)
            image = image.resize((width, height), Image.Resampling.LANCZOS)
        resized.append(image)
    header, gap, margin = 120, 28, 24
    height = header + sum(image.height for image in resized) + gap * (len(resized) - 1) + 2 * margin
    canvas = Image.new("RGB", (width + 2 * margin, height), BG)
    draw = ImageDraw.Draw(canvas)
    draw.text((margin + 25, 28), title, fill=INK, font=font(42))
    y = header
    for index, image in enumerate(resized):
        canvas.paste(image, (margin, y))
        y += image.height
        if index < len(resized) - 1:
            draw.line((margin, y + gap // 2, width + margin, y + gap // 2), fill="#B9C7D2", width=3)
            y += gap
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    canvas.save(path, dpi=(300, 300), optimize=True)
    return path


def main() -> None:
    jobs = [
        ("figure1_natural_atlas.png", "Natural assembly atlas across five protein families", ["fig01_empirical_structural_atlas.png", "fig11_natural_topology_indel_function.png"]),
        ("figure2_interface_rewiring.png", "Interface geometry and residue rewiring", ["fig02_empirical_mechanism_atlas.png", "fig03_residue_interface_rewiring.png"]),
        ("figure3_latent_phylogenetics.png", "Uncertainty-aware phylogenetic model validation", ["fig12_latent_state_robustness.png", "fig02_ctmc_validation.png"]),
        ("figure4_sequence_prediction.png", "Sequence motifs and leakage-safe prediction", ["fig04_sequence_motif_validation.png", "fig06_prediction_validation.png"]),
        ("figure5_paths_energy.png", "Epistatic mutational paths and free-energy estimators", ["fig07_mutational_paths.png", "fig08_free_energy_validation.png"]),
        ("figure6_workflow.png", "Multiscale reproducible analysis architecture", ["fig01_multiscale_workflow.png"]),
    ]
    for name, title, sources in jobs:
        print(stack(name, title, sources))


if __name__ == "__main__":
    main()
