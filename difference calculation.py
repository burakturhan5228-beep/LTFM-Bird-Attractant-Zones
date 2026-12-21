import os, csv, math, numpy as np
from osgeo import gdal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Circle, Polygon
from qgis.core import (QgsProject, QgsRasterLayer, QgsPalettedRasterRenderer, QgsVectorLayer,
                       QgsFeature, QgsGeometry, QgsPointXY, QgsFillSymbol)
from qgis.PyQt.QtGui import QColor
gdal.UseExceptions()

BASE = r"C:\Users\sky_b\Desktop\QGIS Proje\LTFM"
SRC = BASE + r"\Analiz_30m"
OUT = BASE + r"\Analiz_Risk13km"
os.makedirs(OUT, exist_ok=True)
CX, CY = 646769, 4570831
D = 13000
RINGS = [(0, 3000, "0-3 km"), (3000, 5000, "3-5 km"), (5000, 10000, "5-10 km"), (10000, 13000, "10-13 km")]

# DOLDUR: pist uclari (N ve S), EPSG:32635 (X, Y)
RWY = {
    "34R-16L": {"N": (643103, 4573301), "S": (643235, 4569590)},
    "35R-17L": {"N": (644593, 4573349), "S": (644750, 4569273)},
    "35L-17R": {"N": (644388, 4573335), "S": (644534, 4569274)},
    "34L-16R": {"N": (642890, 4573297), "S": (643022, 4569586)},
    "36-18": {"N": (647048, 4572400), "S": (647160, 4569376)},
}
assert all(v[k] != (0, 0) for v in RWY.values() for k in v), "Pist ucu koordinatlarini gir"

ANG, HW0, KAPPA = 10, 150, 1.5
TH_MED, TH_HIGH = 0.3, 0.6
MERGE = {7: 3, 8: 3}
NAMES = {1: "Water body", 2: "Wetland", 3: "Yapay yuzey", 4: "Cultivated", 5: "Forest", 6: "Grass", 9: "Bare soil"}
W = {1: 1.0, 2: 1.0, 3: 0.15, 4: 0.7, 5: 0.3, 6: 0.6, 9: 0.3}   # varsayim: kaynakla destekle

def tr(x, nd=2): return str(round(float(x), nd)).replace(".", ",")

# Eski katmanlar (dosya kilidi olmasin)
for nm in ["Risk 2026 (13 km)", "13 km halkalar", "13 km koniler"]:
    for l in QgsProject.instance().mapLayersByName(nm):
        QgsProject.instance().removeMapLayer(l.id())

# 1) Oku
ds = gdal.Open(f"{SRC}\\2026_30m.tif")
a = ds.GetRasterBand(1).ReadAsArray(); gt = ds.GetGeoTransform(); proj = ds.GetProjection(); ds = None
a[a > 9] = 0
for k, v in MERGE.items(): a[a == k] = v
dm = gdal.Open(f"{SRC}\\sea_mask_30m.tif"); sea = dm.GetRasterBand(1).ReadAsArray().astype(bool); dm = None
rows, cols = a.shape
RES = gt[1]; HA = RES * RES / 10000
xmin, xmax, ymax = gt[0], gt[0] + cols*RES, gt[3]; ymin = gt[3] + rows*gt[5]
assert CX-D > xmin and CX+D < xmax and CY-D > ymin and CY+D < ymax, "13 km halka extent disina tasiyor"
xs = xmin + (np.arange(cols) + 0.5) * RES
ys = ymax + (np.arange(rows) + 0.5) * gt[5]
PX, PY = np.meshgrid(xs, ys)
dist = np.hypot(PX - CX, PY - CY)
valid = (a > 0) & ~sea & (dist <= D)

# 2) ICAO Annex 14 hassas yaklasma yuzeyi (Kod 3/4), plan gorunumu
INNER_W = 280          # ic kenar uzunlugu (m); guncel surumde 300 olabilir
DIST_THR = 60          # ic kenarin esige uzakligi (m)
DIVERG = 0.15          # her yana %15
APP_L = 15000          # toplam uzunluk (m)
cone = np.zeros((rows, cols), bool); polys = []
for name, e in RWY.items():
    N, S_ = np.array(e["N"], float), np.array(e["S"], float)
    u = (N - S_) / np.linalg.norm(N - S_)
    for thr, d in ((N, u), (S_, -u)):
        start = thr + DIST_THR * d           # ic kenarin ortasi (esikten 60 m disarida)
        nn = np.array([-d[1], d[0]])
        al = (PX - start[0])*d[0] + (PY - start[1])*d[1]
        ac = (PX - start[0])*nn[0] + (PY - start[1])*nn[1]
        cone |= (al >= 0) & (al <= APP_L) & (np.abs(ac) <= INNER_W/2 + DIVERG*al)
        w1 = INNER_W/2 + DIVERG*APP_L
        polys.append([start + INNER_W/2*nn, start + APP_L*d + w1*nn,
                      start + APP_L*d - w1*nn, start - INNER_W/2*nn])

# 3) Risk
lut = np.zeros(256, np.float64)
for k, v in W.items(): lut[k] = v
f = np.clip(1 - dist/D, 0, 1)
R = np.clip(lut[a] * f * np.where(cone, KAPPA, 1.0), 0, 1)
cls = np.zeros((rows, cols), np.uint8)
cls[valid & (R < TH_MED)] = 1
cls[valid & (R >= TH_MED) & (R < TH_HIGH)] = 2
cls[valid & (R >= TH_HIGH)] = 3

def write_tif(path, arr, dtype, nod):
    d = gdal.GetDriverByName("GTiff").Create(path, cols, rows, 1, dtype, ["COMPRESS=LZW"])
    d.SetGeoTransform(gt); d.SetProjection(proj)
    b = d.GetRasterBand(1); b.WriteArray(arr); b.SetNoDataValue(nod); b.FlushCache(); b = None; d = None
write_tif(f"{OUT}\\risk_sinif_2026.tif", cls, gdal.GDT_Byte, 0)
write_tif(f"{OUT}\\risk_skor_2026.tif", np.where(valid, R, -1).astype(np.float32), gdal.GDT_Float32, -1)

# 4) Istatistik
with open(f"{OUT}\\risk_halka_2026.csv", "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh, delimiter=";")
    w.writerow(["Halka", "Kara_ha", "Orta_ha", "Yuksek_ha", "Orta+Yuksek_%", "Ort_R", "Koni_ici_yuksek_ha"])
    for lo, hi, nm in RINGS + [(0, D, "0-13 km (toplam)")]:
        m = valid & (dist >= lo) & (dist < hi) if hi < D or lo > 0 else valid
        c = np.bincount(cls[m], minlength=4)
        w.writerow([nm, tr(m.sum()*HA), tr(c[2]*HA), tr(c[3]*HA), tr(100*(c[2]+c[3])/max(m.sum(), 1)),
                    tr(R[m].mean(), 4), tr(((cls == 3) & cone & m).sum()*HA)])
with open(f"{OUT}\\risk_sinif_halka_2026.csv", "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh, delimiter=";")
    w.writerow(["Halka", "Sinif", "Orta_ha", "Yuksek_ha"])
    for lo, hi, nm in RINGS:
        m = valid & (dist >= lo) & (dist < hi)
        for k, nmk in NAMES.items():
            w.writerow([nm, nmk, tr(((cls == 2) & (a == k) & m).sum()*HA), tr(((cls == 3) & (a == k) & m).sum()*HA)])

# 5) QGIS katmanlari
rl = QgsRasterLayer(f"{OUT}\\risk_sinif_2026.tif", "Risk 2026 (13 km)")
rl.setRenderer(QgsPalettedRasterRenderer(rl.dataProvider(), 1, [
    QgsPalettedRasterRenderer.Class(1, QColor(255, 255, 255, 0), "Dusuk (R < 0,3)"),
    QgsPalettedRasterRenderer.Class(2, QColor("#ff9a1f"), "Orta (0,3 <= R < 0,6)"),
    QgsPalettedRasterRenderer.Class(3, QColor("#d7191c"), "Yuksek (R >= 0,6)")]))
QgsProject.instance().addMapLayer(rl)

def poly_layer(name, geoms, outline, width="0.6"):
    l = QgsVectorLayer("Polygon?crs=EPSG:32635&field=ad:string", name, "memory")
    fs = []
    for lab, g in geoms:
        ft = QgsFeature(l.fields()); ft.setGeometry(g); ft.setAttributes([lab]); fs.append(ft)
    l.dataProvider().addFeatures(fs)
    l.renderer().setSymbol(QgsFillSymbol.createSimple({"color": "0,0,0,0", "outline_color": outline, "outline_width": width}))
    QgsProject.instance().addMapLayer(l)
ctr = QgsGeometry.fromPointXY(QgsPointXY(CX, CY))
bufs = {r: ctr.buffer(r, 120) for r in (3000, 5000, 10000, 13000)}
poly_layer("13 km halkalar", [(f"{r/1000:g} km", bufs[r]) for r in bufs], "255,255,255,255")
poly_layer("13 km koniler", [("koni", QgsGeometry.fromPolygonXY([[QgsPointXY(*p) for p in pl]])) for pl in polys], "0,70,255,255")

from qgis.core import (QgsPalLayerSettings, QgsVectorLayerSimpleLabeling,
                       QgsTextFormat, QgsTextBufferSettings)
for l in QgsProject.instance().mapLayersByName("13 km etiketler"):
    QgsProject.instance().removeMapLayer(l.id())
pl = QgsVectorLayer("Point?crs=EPSG:32635&field=ad:string", "13 km etiketler", "memory")
fs = []
for r in (3000, 5000, 10000, 13000):
    ft = QgsFeature(pl.fields())
    ft.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(CX + r + 150, CY)))   # dogu yonu, halkanin hemen disi
    ft.setAttributes([f"{r//1000} km"])
    fs.append(ft)
pl.dataProvider().addFeatures(fs)
fmt = QgsTextFormat()
fmt.setSize(12); fmt.setColor(QColor("white"))
buf = QgsTextBufferSettings(); buf.setEnabled(True); buf.setSize(1.2); buf.setColor(QColor("black"))
fmt.setBuffer(buf)
st = QgsPalLayerSettings(); st.fieldName = "ad"; st.setFormat(fmt)
pl.setLabeling(QgsVectorLayerSimpleLabeling(st)); pl.setLabelsEnabled(True)
pl.renderer().symbol().setSize(1.5)
QgsProject.instance().addMapLayer(pl)

# 6) Sekil
img = cls.astype(int); img[sea] = 4
cmap = ListedColormap(["#ffffff00", "#ffffff00", "#ff9a1f", "#d7191c", "#dbe7f3"])
fig, ax = plt.subplots(figsize=(11, 11))
ax.set_facecolor("#f4f1ea")
ax.imshow(img, cmap=cmap, vmin=0, vmax=4, interpolation="nearest", extent=[xmin, xmax, ymin, ymax])
for r in (3000, 5000, 10000, 13000):
    ax.add_patch(Circle((CX, CY), r, fill=False, ec="k", ls="--", lw=0.9))
    ax.text(CX, CY + r + 150, f"{r//1000} km", ha="center", fontsize=9)
for pl in polys: ax.add_patch(Polygon(pl, fill=False, ec="#0046ff", lw=1.2))
ax.plot(CX, CY, "k*", ms=12)
ax.set_xlim(CX - 13800, CX + 13800); ax.set_ylim(CY - 13800, CY + 13800)
ax.set_xticks([]); ax.set_yticks([]); ax.set_title("LTFM 2026 - Kus cekiciligi risk bolgeleri (ARP, 13 km)", fontsize=14)
ax.legend(handles=[Patch(fc="#d7191c", ec="k", label="Yuksek risk (R >= 0,6)"),
                   Patch(fc="#ff9a1f", ec="k", label="Orta risk (0,3 <= R < 0,6)"),
                   Patch(fc="#dbe7f3", ec="k", label="Deniz (maskeli)"),
                   Patch(fc="none", ec="#0046ff", label="Yaklasma/kalkis konisi"),
                   Patch(fc="none", ec="k", ls="--", label="ICAO halkalari (3-5-10-13 km)")],
          loc="lower center", bbox_to_anchor=(0.5, -0.13), ncol=3, fontsize=10)
plt.savefig(f"{OUT}\\risk_haritasi_2026_13km.png", dpi=200, bbox_inches="tight")
print("Bitti:", OUT)