import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
# ---------------------------------------------------------
# 2026 verified data (Table 3, Table 7, and exact pixel totals)
# Zero un-weighted legacy CSV values used.
# ---------------------------------------------------------
rings = ["0–3 km", "3–5 km", "5–10 km", "10–13 km*"]
classes = [
    "Water and wetland\n(w = 1.00)",
    "Cultivated land\n(w = 0.70)",
    "Grass\n(w = 0.60)",
    "Forest\n(w = 0.30)",
    "Bare soil\n(w = 0.30)",
    "Impervious surface\n(w = 0.15)",
]
# High-attractant zone area (ha) in 2026 from Table 7
high_ha = np.array([
    [21.0, 146.1, 102.8, 0.0],   # Water and wetland
    [0.1,    0.3,   0.4, 0.0],   # Cultivated land
    [17.9,  93.4,   0.0, 0.0],   # Grass (inside approach surfaces only)
    [0.0,    0.0,   0.0, 0.0],   # Forest
    [0.0,    0.0,   0.0, 0.0],   # Bare soil
    [0.0,    0.0,   0.0, 0.0],   # Impervious surface
])
# Exact 2026 total class area (ha) per distance ring (0.09 ha/pixel)
total_ha = np.array([
    [  21.0,  146.1,  539.6,  388.0],   # Water and wetland (sum 1094.6 ha)
    [   1.5,    1.4,  133.9,  307.4],   # Cultivated land   (sum  444.2 ha)
    [ 171.0,  932.2, 7174.7, 5481.8],   # Grass             (sum 13759.7 ha)
    [  37.3,  360.4, 2709.5, 3902.2],   # Forest            (sum 7009.3 ha)
    [1483.9, 2522.4, 4806.2, 2614.9],   # Bare soil         (sum 11427.4 ha)
    [1112.5, 1063.3, 1598.7,  936.5],   # Impervious        (sum 4711.0 ha)
])
# ---------------------------------------------------------
# Styling (matches AAAS / Figure 2 color palette)
# ---------------------------------------------------------
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
})
cmap = LinearSegmentedColormap.from_list(
    "attractant_hot",
    ["#fff2cc", "#fdae61", "#e6550d", "#b10026"],
    N=256,
)
norm = Normalize(vmin=0.0, vmax=150.0)
fig, ax = plt.subplots(figsize=(7.6, 4.9))
n_rows, n_cols = high_ha.shape
# Draw cells individually for crisp 0.0 ha vs >0 ha separation
for i in range(n_rows):
    for j in range(n_cols):
        val = high_ha[i, j]
        tot = total_ha[i, j]
        if val > 0:
            facecolor = cmap(norm(val))
        else:
            facecolor = "#f3f4f6"
        rect = Rectangle(
            (j - 0.5, i - 0.5), 1, 1,
            facecolor=facecolor,
            edgecolor="white",
            linewidth=2.0,
        )
        ax.add_patch(rect)
        # Text colors for strong contrast
        if val >= 85:
            main_color, sub_color = "white", "#f2f2f2"
        elif val > 0:
            main_color, sub_color = "#1a1a1a", "#3d3d3d"
        else:
            main_color, sub_color = "#7a7a7a", "#8c8c8c"
        # Mark grass high-zone cells (approach-surface only) with dagger
        dagger = r"$^{\dagger}$" if (i == 2 and val > 0) else ""
        ax.text(
            j, i - 0.11,
            f"{val:.1f} ha{dagger}",
            ha="center", va="center",
            fontsize=9.5,
            fontweight="bold" if val > 0 else "normal",
            color=main_color,
        )
        ax.text(
            j, i + 0.18,
            f"(of {tot:,.1f} ha)",
            ha="center", va="center",
            fontsize=7.3,
            color=sub_color,
        )
# Subtle dashed frame highlighting outer 10–13 km column (Eq. 4 cutoff)
outer_box = Rectangle(
    (2.5, -0.5), 1, n_rows,
    facecolor="none",
    edgecolor="#555555",
    linewidth=1.1,
    linestyle="--",
    zorder=4,
)
ax.add_patch(outer_box)
ax.set_xlim(-0.5, n_cols - 0.5)
ax.set_ylim(n_rows - 0.5, -0.5)
ax.set_xticks(np.arange(n_cols))
ax.set_xticklabels(rings, fontsize=10, fontweight="bold")
ax.xaxis.tick_top()
ax.set_xlabel("Distance ring from aerodrome reference point (ARP)", labelpad=10, fontweight="bold")
ax.xaxis.set_label_position("top")
ax.set_yticks(np.arange(n_rows))
ax.set_yticklabels(classes, fontsize=9, fontweight="bold")
ax.set_ylabel("Land cover class (assumed weight w)", labelpad=10, fontweight="bold")
ax.tick_params(length=0)
for spine in ax.spines.values():
    spine.set_visible(False)
# Colorbar
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, fraction=0.036, pad=0.03, aspect=26)
cbar.set_label("High-attractant zone area, 2026 (ha)", fontsize=9, fontweight="bold", labelpad=8)
cbar.ax.tick_params(labelsize=8.5)
cbar.outline.set_edgecolor("#444444")
cbar.outline.set_linewidth(0.7)
# Explanatory footnote
fig.text(
    0.02, 0.015,
    "* Beyond ~10.4 km, index R < 0.3 for all classes under Equation 4; 0.0 ha does not imply absence of attractive habitat.\n"
    "† Grass reached the high zone (R ≥ 0.6) only inside modeled approach surfaces within ~4.3 km of the ARP. "
    "This matrix summarizes habitat potential only, not strike risk.",
    fontsize=7.3,
    color="#444444",
    va="bottom",
    ha="left",
)
plt.tight_layout(rect=[0.0, 0.075, 1.0, 1.0])
fig.savefig("figure4_screening_matrix.pdf", bbox_inches="tight")
fig.savefig("figure4_screening_matrix.png", dpi=300, bbox_inches="tight")
plt.close(fig)
print("Saved figure4_screening_matrix.pdf and figure4_screening_matrix.png")