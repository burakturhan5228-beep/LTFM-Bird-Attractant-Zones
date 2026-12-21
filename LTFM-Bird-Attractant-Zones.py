import numpy as np, math
from osgeo import gdal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Circle
from osgeo import ogr
gdal.UseExceptions()

BASE = r"C:\Users\sky_b\Desktop\QGIS Proje\LTFM"
RISK_TIF = BASE + r"\Analiz_Risk13km\risk_sinif_2026.tif"
SULAK_SHP = BASE + r"\sulak_gozlem.shp"
OUT_PNG = BASE + r"\Figure2_2026_risk.png"
CX, CY = 646769, 4570831

# BURAYA gerçek pist koordinatlarınızı yazın
RWY = {
    "34R-16L": {"N": (643099, 4573381), "S": (643236, 4569515)},
    "34L-16R": {"N": (642886, 4573379), "S": (643025, 4569505)},
    "35R-17L": {"N": (644591, 4573428), "S": (644753, 4569197)},
    "35L-17R": {"N": (644386, 4573415), "S": (644534, 4569201)},
    "36-18": {"N": (647046, 4572480), "S": (647163, 4569294)},
}
assert all(v[k] != (0, 0) for v in RWY.values() for k in v), "RWY koordinatlarini girin"

INNER_W, DIST_THR, DIVERG, APP_L = 280, 60, 0.15, 15000

ds = gdal.Open(RISK_TIF)
cls = ds.GetRasterBand(1).ReadAsArray()
gt = ds.GetGeoTransform()
rows, cols = cls.shape
xmin, xmax = gt[0], gt[0] + cols*gt[1]
ymax, ymin = gt[3], gt[3] + rows*gt[5]

# ICAO yaklaşma yüzeyi poligonları
cone_polys = []
for name, e in RWY.items():
    N, S_ = np.array(e["N"], float), np.array(e["S"], float)
    u = (N - S_) / np.linalg.norm(N - S_)
    for thr, d in ((N, u), (S_, -u)):
        start = thr + DIST_THR * d
        nn = np.array([-d[1], d[0]])
        w1 = INNER_W/2 + DIVERG*APP_L
        poly = [start + INNER_W/2*nn, start + APP_L*d + w1*nn,
                start + APP_L*d - w1*nn, start - INNER_W/2*nn]
        cone_polys.append(poly)

names = {1: "West pond", 2: "Central pond cluster", 3: "East, large cluster"}
dv = ogr.Open(SULAK_SHP)
lyr = dv.GetLayer(0)
clusters = []
for ft in lyr:
    g = ft.GetGeometryRef()
    cx, cy = g.Centroid().GetX(), g.Centroid().GetY()
    r = g.GetGeometryRef(0) if g.GetGeometryCount() else g
    pts = [(r.GetX(i), r.GetY(i)) for i in range(r.GetPointCount())]
    fid = ft.GetFID() + 1
    clusters.append((names.get(fid, f"alan_{fid}"), pts, cx, cy))

cmap = ListedColormap(["#ffffff00", "#ffffff00", "#ff9a1f", "#d7191c"])
fig, ax = plt.subplots(figsize=(9.5, 9.5), facecolor="white")
ax.set_facecolor("#f4f1ea")
ax.imshow(cls, cmap=cmap, vmin=0, vmax=3, interpolation="nearest",
          extent=[xmin, xmax, ymin, ymax])

for r in (3000, 5000, 10000, 13000):
    ax.add_patch(Circle((CX, CY), r, fill=False, ec="black", ls="--", lw=0.9))
    ax.text(CX, CY + r + 150, f"{r//1000} km", ha="center", fontsize=9)

# Yaklaşma konileri (mavi)
for poly in cone_polys:
    xs = [p[0] for p in poly] + [poly[0][0]]
    ys = [p[1] for p in poly] + [poly[0][1]]
    ax.plot(xs, ys, color="#0046ff", lw=1.2)

# ========== PİST ÇİZGİLERİ (kalın siyah) ==========
for name, e in RWY.items():
    N = e["N"]
    S = e["S"]
    ax.plot([N[0], S[0]], [N[1], S[1]],
            color="black", lw=2.8, solid_capstyle="round", zorder=5)
# =================================================

for label, pts, cx, cy in clusters:
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color="#1b7a1b", lw=1.6)
    ax.annotate(label, (cx, cy), xytext=(cx + 500, cy + 500),
                fontsize=9, color="#1b7a1b", fontweight="bold",
                arrowprops=dict(arrowstyle="-", color="#1b7a1b", lw=0.8))

ax.plot(CX, CY, "k*", ms=12)
ax.set_xlim(CX - 13800, CX + 13800)
ax.set_ylim(CY - 13800, CY + 13800)

# Kuzey oku
ax.annotate("N", xy=(CX + 11500, CY + 11500), xytext=(CX + 11500, CY + 10000),
            ha="center", fontsize=12, fontweight="bold",
            arrowprops=dict(facecolor="black", width=4, headwidth=12, headlength=10))

# Ölçek çubuğu
sb_x0, sb_y = CX - 13200, CY - 13000
ax.plot([sb_x0, sb_x0 + 5000], [sb_y, sb_y], color="black", lw=2.5)
ax.plot([sb_x0, sb_x0], [sb_y - 150, sb_y + 150], color="black", lw=2.5)
ax.plot([sb_x0 + 5000, sb_x0 + 5000], [sb_y - 150, sb_y + 150], color="black", lw=2.5)
ax.text(sb_x0 + 2500, sb_y - 450, "5 km", ha="center", fontsize=9)

ax.text(0.01, -0.03,
        f"CRS: WGS 84 / UTM zone 35N (EPSG:32635); ARP: {CX} E, {CY} N",
        transform=ax.transAxes, fontsize=8, ha="left")

ax.set_xticks([]); ax.set_yticks([])
ax.set_title("LTFM 2026: bird-attractant zones within 13 km of the ARP", fontsize=13)

ax.legend(handles=[
    Patch(fc="#d7191c", ec="k", label="High (R ≥ 0.6)"),
    Patch(fc="#ff9a1f", ec="k", label="Medium (0.3 ≤ R < 0.6)"),
    Patch(fc="none", ec="#0046ff", label="ICAO approach surface (Annex 14, Code 3/4)"),
    Patch(fc="none", ec="black", ls="--", label="Rings at 3, 5, 10, 13 km"),
    Patch(fc="none", ec="#1b7a1b", label="Field-verified wetland/pond clusters (Table S5)"),
], loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=9)

plt.savefig(OUT_PNG, dpi=220, bbox_inches="tight", facecolor="white")
print("Bitti:", OUT_PNG)