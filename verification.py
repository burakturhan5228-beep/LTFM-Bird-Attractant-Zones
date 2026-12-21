import csv, numpy as np
from osgeo import ogr

BASE = r"C:\Users\sky_b\Desktop\QGIS Proje\LTFM"
OUT = BASE + r"\Dogrulama"
CL = [1, 2, 3, 4, 5, 6, 9]
NAMES = ["Water", "Wetland", "Impervious", "Cultivated", "Forest", "Grass", "Bare soil"]
def tr(x, nd=3): return str(round(float(x), nd)).replace(".", ",")

for y in (2013, 2020, 2026):
    ds = ogr.Open(f"{OUT}\\dogrulama_{y}.gpkg"); lyr = ds.GetLayer(0)
    m, r, bos = [], [], 0
    for ft in lyr:
        rr = ft.GetField("ref")
        if rr in CL: m.append(ft.GetField("m")); r.append(rr)
        else: bos += 1
    ds = None
    area = {}
    with open(f"{OUT}\\alan_{y}.csv") as f:
        for row in csv.DictReader(f): area[int(row["sinif"])] = float(row["piksel"])
    k = len(CL); n = np.zeros((k, k))
    for a_, b_ in zip(m, r): n[CL.index(a_), CL.index(b_)] += 1
    ni = n.sum(1); N = n.sum()
    W = np.array([area[c] for c in CL]); W = W / W.sum()
    p = np.zeros((k, k))
    for i in range(k):
        if ni[i] > 0: p[i, :] = W[i] * n[i, :] / ni[i]
    oa = np.trace(p)
    ua = np.array([n[i, i]/ni[i] if ni[i] > 0 else np.nan for i in range(k)])
    pc = p.sum(0)
    pa = np.array([p[j, j]/pc[j] if pc[j] > 0 else np.nan for j in range(k)])
    se = np.sqrt(np.nansum([W[i]**2*ua[i]*(1-ua[i])/(ni[i]-1) for i in range(k) if ni[i] > 1]))
    po = np.trace(n)/N; pe = (n.sum(1)*n.sum(0)).sum()/N**2
    kappa = (po-pe)/(1-pe)
    with open(f"{OUT}\\dogruluk_{y}.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["Harita \\ Referans"] + NAMES + ["Toplam", "Kullanici dogrulugu"])
        for i in range(k):
            w.writerow([NAMES[i]] + [int(x) for x in n[i]] + [int(ni[i]), tr(ua[i])])
        w.writerow(["Uretici dogrulugu"] + [tr(x) for x in pa])
        w.writerow([]); w.writerow(["Genel dogruluk (alan agirlikli)", tr(oa)]); w.writerow(["Standart hata", tr(se)])
        w.writerow(["Genel dogruluk (agirliksiz)", tr(po)]); w.writerow(["Kappa", tr(kappa)]); w.writerow(["n", int(N)])
    print(y, "n =", int(N), "| bos etiket:", bos, "| OA % =", round(100*oa, 1), "±", round(100*se, 1),
          "| kappa =", round(kappa, 3))