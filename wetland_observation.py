import csv
from osgeo import gdal, ogr
gdal.UseExceptions()

BASE = r"C:\Users\sky_b\Desktop\QGIS Proje\LTFM"
SULAK_SHP = BASE + r"\sulak_gozlem.shp"
RISK_TIF = BASE + r"\Analiz_Risk13km\risk_skor_2026.tif"   # Path'ten teyit edin
OUT_CSV = BASE + r"\sulak_gozlem_sonuc.csv"

ds_r = gdal.Open(RISK_TIF)
gt = ds_r.GetGeoTransform()
band = ds_r.GetRasterBand(1)
nod = band.GetNoDataValue()
RES = gt[1]

ds_v = ogr.Open(SULAK_SHP)
lyr = ds_v.GetLayer(0)

rows = []
for ft in lyr:
    geom = ft.GetGeometryRef()
    ad = f"alan_{ft.GetField('id')}"
    env = geom.GetEnvelope()
    xoff = max(0, int((env[0] - gt[0]) / gt[1]))
    yoff = max(0, int((gt[3] - env[3]) / -gt[5]))
    xend = min(ds_r.RasterXSize, int((env[1] - gt[0]) / gt[1]) + 1)
    yend = min(ds_r.RasterYSize, int((gt[3] - env[2]) / -gt[5]) + 1)
    xsize, ysize = xend - xoff, yend - yoff
    if xsize <= 0 or ysize <= 0:
        print(ad, "UYARI: poligon raster disinda, atlandi"); continue
    sub = band.ReadAsArray(xoff, yoff, xsize, ysize)

    mem = ogr.GetDriverByName("Memory").CreateDataSource("m")
    mlyr = mem.CreateLayer("m", lyr.GetSpatialRef(), ogr.wkbPolygon)
    mft = ogr.Feature(mlyr.GetLayerDefn()); mft.SetGeometry(geom); mlyr.CreateFeature(mft)
    mask_ds = gdal.GetDriverByName("MEM").Create("", xsize, ysize, 1, gdal.GDT_Byte)
    mask_ds.SetGeoTransform((gt[0] + xoff*gt[1], gt[1], 0, gt[3] + yoff*gt[5], 0, gt[5]))
    mask_ds.SetProjection(ds_r.GetProjection())
    gdal.RasterizeLayer(mask_ds, [1], mlyr, burn_values=[1])
    mask = mask_ds.GetRasterBand(1).ReadAsArray().astype(bool)

    valid = mask & (sub != nod) if nod is not None else mask
    n_piksel = int(valid.sum())
    alan_ha = n_piksel * RES * RES / 10000
    ort_skor = float(sub[valid].mean()) if n_piksel > 0 else float("nan")
    maks_skor = float(sub[valid].max()) if n_piksel > 0 else float("nan")
    rows.append([ad, n_piksel, round(alan_ha, 2), round(ort_skor, 4), round(maks_skor, 4)])
    print(ad, "piksel:", n_piksel, "alan(ha):", round(alan_ha, 2), "ort.skor:", round(ort_skor, 4))

with open(OUT_CSV, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f, delimiter=";")
    w.writerow(["Alan_adi", "Piksel", "Alan_ha", "Ortalama_skor", "Maksimum_skor"])
    w.writerows(rows)
print("Bitti:", OUT_CSV)