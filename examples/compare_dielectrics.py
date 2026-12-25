"""Reproduce the MoS2 dielectric comparison in the README."""

import argparse
from importlib.util import find_spec
from io import StringIO
from pathlib import Path

from mrt import mos2_reference, run_material
from mrt.io import read_json, write_csv, write_json

DIELECTRICS = ("AlN", "hBN", "Al2O3", "SiO2", "SrTiO3", "CaF2", "HfO2", "ZrO2")


def plot(results, output):
    import matplotlib as mpl
    from matplotlib.figure import Figure

    rows = sorted(
        (
            (r["state"]["bottom_dielectric"], r["sheet_transport"]["armchair"])
            for r in results
        ),
        key=lambda item: item[1]["mobility_cm2_V_s"],
        reverse=True,
    )
    ink, gray, teal, orange = "#122e48", "#435d70", "#167471", "#b84d20"
    subscript = str.maketrans("23", "₂₃")
    fig = Figure(figsize=(10.5, 4.65))
    ax = fig.add_axes((0.125, 0.102, 0.615, 0.666))
    ax.set(xlim=(0, 100), ylim=(len(rows) - 0.5, -0.5), yticks=[])
    ax.set_xticks(range(0, 101, 20))
    ax.tick_params(axis="x", colors=gray, length=0, labelsize=10, pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#dce6eb", linewidth=0.8)
    for spine in ax.spines.values():
        spine.set_visible(False)

    fig.text(0.026, 0.91, "Armchair mobility in monolayer MoS₂",
             fontsize=18, weight="bold", color=ink)
    state = results[0]["state"]
    density = results[0]["meta"]["n0"]
    fig.text(
        0.026, 0.845,
        f"{state['temperature_K']:g} K    ·    Vacuum above the sheet    ·    "
        f"n = {density / 1e13:.3f} × 10¹³ cm⁻²    ·    "
        f"Charged impurities  {state['impurity_density_cm2'] / 1e12:g} × 10¹² cm⁻²",
        fontsize=11, color=gray,
    )
    for x, label, align in (
        (-2, "Substrate", "right"), (0, "Mobility (cm² V⁻¹ s⁻¹)", "left"),
        (113, "μ", "right"), (137, "Rₛ (kΩ/□)", "right"),
    ):
        ax.text(x, -0.87, label, ha=align, color=ink, weight="bold", fontsize=11)

    for i, (name, data) in enumerate(rows):
        value = data["mobility_cm2_V_s"]
        resistance = data["resistance_ohm_square"] / 1000
        color = orange if name == "SiO2" else teal
        ax.barh(i, value, height=0.42, color=color)
        for x, label in ((-2, name.translate(subscript)), (113, f"{value:.2f}"),
                         (137, f"{resistance:.2f}")):
            ax.text(x, i, label, va="center", ha="right", fontsize=11,
                    color=orange if name == "SiO2" else ink)

    with mpl.rc_context({"svg.fonttype": "none", "svg.hashsalt": "mrt-lbte"}):
        svg = StringIO()
        fig.savefig(svg, format="svg", metadata={
            "Date": None,
            "Title": "Calculated armchair transport in monolayer MoS₂ at 300 K",
            "Description": "Eight dielectric presets at the same carrier and impurity densities.",
        })
    text = "\n".join(line.rstrip() for line in svg.getvalue().splitlines())
    output.write_text(text + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("results/dielectrics"))
    parser.add_argument("--plot", action="store_true", help="Write an SVG with Matplotlib")
    args = parser.parse_args()
    if args.plot and find_spec("matplotlib") is None:
        parser.error('Install plotting support with python -m pip install ".[plot]"')
    out = args.output_dir
    if out.exists():
        parser.error(f"{out} already exists. Choose a new --output-dir.")

    material = mos2_reference()
    state = read_json(Path(__file__).parent / "states/sio2.json")
    out.mkdir(parents=True)
    results = []
    for name in DIELECTRICS:
        result = run_material(material, state | {"bottom_dielectric": name, "label": name})
        write_json(out / f"{name}.json", result)
        results.append(result)
        print(f"{name:8} {result['meta']['muAT_g']:8.3f} cm^2/(V s)", flush=True)
    write_csv(out / "sheet_transport.csv", results)
    if args.plot:
        plot(results, out / "dielectrics.svg")


if __name__ == "__main__":
    main()
