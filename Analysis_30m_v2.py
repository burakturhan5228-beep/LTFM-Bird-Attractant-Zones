import os, csv, numpy as np
from osgeo import gdal
gdal.UseExceptions()

BASE = r"C:\Users\sky_b\Desktop\QGIS Proje\LTFM"
PATHS = {2013: BASE + r"\2013\Class_2013_v2.tif",
         2020: BASE + r"\2020\Class_2020.tif",
         2026: BASE + r"\2026\Class_2026.tif"}
SEA_SHP = BASE + r"\sea.shp"
OUT = BASE + r"\Analiz_30m_v2"
os.makedirs(OUT, exist_ok=True)

CX, CY = 646769, 4570831          # ARP (ARFF-3 noktasi), EPSG:32635
RES = 30
RINGS = [(0, 3000, "0-3 km"), (3000, 5000, "3-5 km"), (5000, 10000, "5-10 km"),
         (10000, 13000, "10-13 km"), (0, 13000, "0-13 km (toplam)")]
MERGE = {7: 3, 8: 3}              # insaat ve havalimani -> yapay yuzey
NAMES = {1: "Water body", 2: "Wetland", 3: "Yapay yuzey", 4: "Cultivated",
         5: "Forest", 6: "Grass", 9: "Bare soil"}
W = {1: 1.0, 2: 1.0, 3: 0.15, 4: 0.7, 5: 0.3, 6: 0.6, 9: 0.3}   # varsayim, kaynakla destekle

def tr(x, nd=2): return str(round(float(x), nd)).replace(".", ",")

# 1) Ortak alan (kesisim), 2013 gridine oturtulmus
ext = {}
for y, p in PATHS.items():
    d = gdal.Open(p); gt = d.GetGeoTransform()
    ext[y] = (gt[0], gt[3] + gt[5]*d.RasterYSize, gt[0] + gt[1]*d.RasterXSize, gt[3])
    print(y, "piksel:", gt[1], "extent:", ext[y]); d = None
g13 = gdal.Open(PATHS[2013]).GetGeoTransform()
ox, oy = g13[0], g13[3]
xmin = max(e[0] for e in ext.values()); ymin = max(e[1] for e in ext.values())
xmax = min(e[2] for e in ext.values()); ymax = min(e[3] for e in ext.values())
xmin = ox + np.ceil((xmin - ox)/RES)*RES;  xmax = ox + np.floor((xmax - ox)/RES)*RES
ymax = oy - np.ceil((oy - ymax)/RES)*RES;  ymin = oy - np.floor((oy - ymin)/RES)*RES
bounds = [float(xmin), float(ymin), float(xmax), float(ymax)]
print("Ortak extent:", bounds)

# 2) 30 m'ye indir (2013: near, 2020 ve 2026: mode), Byte
arr = {}
for y, p in PATHS.items():
    dst = f"{OUT}\\{y}_30m.tif"
    src_ds = gdal.Open(p)
    nod = src_ds.GetRasterBand(1).GetNoDataValue(); src_ds = None
    gdal.Warp(dst, p, outputBounds=bounds, xRes=RES, yRes=RES, dstSRS="EPSG:32635",
              resampleAlg="near" if y == 2013 else "mode", outputType=gdal.GDT_Byte,
              srcNodata=nod, dstNodata=0, creationOptions=["COMPRESS=LZW"])
    ds = gdal.Open(dst); a = ds.GetRasterBand(1).ReadAsArray(); ds = None
    a[a > 9] = 0
    for k, v in MERGE.items(): a[a == k] = v
    arr[y] = a
    cnt = np.bincount(a.ravel(), minlength=10)
    print(y, "sinif dagilimi (%):", {k: round(100*float(cnt[k])/max(cnt[1:].sum(), 1), 1) for k in range(1, 10)})
rows, cols = arr[2013].shape
print("Boyut:", rows, cols)

# 3) Deniz maskesi ve halkalar
m = f"{OUT}\\sea_mask_30m.tif"
gdal.Rasterize(m, SEA_SHP, outputBounds=bounds, xRes=RES, yRes=RES, burnValues=[1],
               initValues=[0], outputType=gdal.GDT_Byte)
dm = gdal.Open(m); sea = dm.GetRasterBand(1).ReadAsArray().astype(bool); dm = None
xs = xmin + (np.arange(cols) + 0.5)*RES
ys = ymax - (np.arange(rows) + 0.5)*RES
dist = np.hypot(xs[None, :] - CX, ys[:, None] - CY)
assert CX-13000 > xmin and CX+13000 < xmax and CY-13000 > ymin and CY+13000 < ymax, \
    "13 km halka extent disina tasiyor"
valid = np.ones((rows, cols), bool)
for a in arr.values(): valid &= (a > 0)          # her uc yilda gecerli piksel
ringmask = {n: (dist >= a) & (dist < b) & ~sea & valid for a, b, n in RINGS}
for n, mk in ringmask.items():
    print(n, "kara alani (ha):", tr(mk.sum()*RES*RES/10000))

# 4) Istatistikler
lut = np.zeros(256, np.float32)
for k, v in W.items(): lut[k] = v
ha = RES*RES/10000
with open(f"{OUT}\\sinif_yuzdeleri_30m.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f, delimiter=";")
    w.writerow(["Halka", "Sinif", "2013_%", "2020_%", "2026_%", "2013_ha", "2020_ha", "2026_ha"])
    for n, mk in ringmask.items():
        c = {y: np.bincount(arr[y][mk], minlength=10) for y in arr}
        for k, nm in NAMES.items():
            tot = {y: max(c[y][1:10].sum(), 1) for y in arr}
            w.writerow([n, nm] + [tr(100*c[y][k]/tot[y]) for y in arr] + [tr(c[y][k]*ha) for y in arr])
with open(f"{OUT}\\risk_skoru_30m.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f, delimiter=";")
    w.writerow(["Yil", "Halka", "Ortalama_skor"])
    for y in arr:
        sc = lut[arr[y]]
        for n, mk in ringmask.items():
            w.writerow([y, n, tr(sc[mk].mean(), 4)])
with open(f"{OUT}\\gecis_matrisi_30m.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f, delimiter=";")
    w.writerow(["Donem", "Halka", "Eski", "Yeni", "Hektar"])
    for a, b in [(2013, 2020), (2020, 2026), (2013, 2026)]:
        for n, mk in ringmask.items():
            code = arr[a][mk].astype(int)*10 + arr[b][mk].astype(int)
            c = np.bincount(code, minlength=100)
            for i in NAMES:
                for j in NAMES:
                    if c[i*10+j] > 0:
                        w.writerow([f"{a}-{b}", n, NAMES[i], NAMES[j], tr(c[i*10+j]*ha)])
print("Bitti:", OUT)