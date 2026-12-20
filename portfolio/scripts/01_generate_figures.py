from pathlib import Path
import json
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
output = root / "figures"

data = json.loads(
    (root / "aggregate_results.json").read_text()
)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False
})

def save(fig, filename):
    with (output / filename).open("xb") as f:
        fig.savefig(
            f, format="png", dpi=300,
            bbox_inches="tight", facecolor="white"
        )
    plt.close(fig)
    print("SAVED:", filename)

labels = {
    "clinical": "Clinical",
    "transcriptomics": "Transcriptomics",
    "clinical_plus_integrated": "Clinical + multi-omics",
    "proteomics": "Proteomics",
    "integrated": "Integrated multi-omics",
    "epigenomics": "Epigenomics",
    "genomics": "Genomics"
}

fig, ax = plt.subplots(figsize=(11, 6))

for i, (name, label) in enumerate(labels.items()):
    m = data["models"][name]

    color = {
        "clinical": "#246BCE",
        "clinical_plus_integrated": "#D97706"
    }.get(name, "#64748B")

    ax.plot(
        [m["min"], m["max"]], [i, i],
        color=color, linewidth=4, alpha=0.55
    )

    ax.scatter(
        m["mean"], i,
        color=color, s=90, zorder=3
    )

    ax.text(
        1.02, i, f"{m['mean']:.4f}",
        transform=ax.get_yaxis_transform(),
        va="center", color=color, fontweight="bold"
    )

ax.axvline(
    0.5, color="#9CA3AF", linestyle="--"
)

ax.set_yticks(range(len(labels)), list(labels.values()))
ax.invert_yaxis()
ax.set_xlim(0, 1)
ax.set_xlabel("Harrell C-index")
ax.set_title(
    "Overall Survival Model Comparison",
    fontsize=17, fontweight="bold", pad=18
)

ax.grid(axis="x", alpha=0.15)

fig.text(
    0.5, 0.015,
    "73 patients | 25 events | 15 validation folds\n"
    "Dots: mean; lines: minimum-maximum across folds, not confidence intervals.",
    ha="center", fontsize=9
)

fig.subplots_adjust(left=0.25, right=0.89, bottom=0.17)

save(fig, "01_survival_model_comparison.png")

fig, ax = plt.subplots(figsize=(9, 5))

names = [
    "genomics",
    "epigenomics",
    "transcriptomics",
    "proteomics"
]

values = [100 * data["pca"][n] for n in names]

bars = ax.barh(
    [n.capitalize() for n in names],
    values,
    color=["#246BCE", "#8B5CF6", "#0D9488", "#D97706"]
)

ax.bar_label(
    bars, fmt="%.2f%%",
    padding=6, fontweight="bold"
)

ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xlabel("Mean explained variance (%)")

ax.set_title(
    "Molecular Variance Retained by PC1",
    fontsize=16, fontweight="bold"
)

ax.grid(axis="x", alpha=0.15)

fig.text(
    0.5, 0.01,
    "Average across training subsets after fold-specific preprocessing.",
    ha="center", fontsize=9
)

fig.tight_layout(rect=[0, 0.05, 1, 1])

save(fig, "02_molecular_pca_variance.png")

s = data["stability"]

fig, ax = plt.subplots(figsize=(9, 4))

names = ["Improved", "Worsened", "Unchanged"]

values = [
    s["improved"],
    s["worsened"],
    s["tied"]
]

bars = ax.bar(
    names, values,
    color=["#16A34A", "#DC2626", "#94A3B8"]
)

ax.bar_label(bars, padding=4, fontweight="bold")
ax.set_ylim(0, 15)
ax.set_ylabel("Number of validation folds")

ax.set_title(
    "Effect of Adding Multi-Omics Features",
    fontsize=16, fontweight="bold"
)

fig.text(
    0.5, 0.01,
    f"Mean paired C-index difference: {s['mean_difference']:+.4f}\n"
    "Repeated folds are dependent; descriptive comparison only.",
    ha="center", fontsize=9
)

ax.grid(axis="y", alpha=0.15)

fig.tight_layout(rect=[0, 0.1, 1, 1])

save(fig, "03_paired_model_stability.png")

print("PORTFOLIO FIGURES: COMPLETE")
