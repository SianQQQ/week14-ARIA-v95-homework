from __future__ import annotations

import io
import json
import math
import urllib.request
from pathlib import Path

import ee
import geemap
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs"
DATA = ROOT / "data"
EXPORTS = ROOT / "exports"
OUT.mkdir(exist_ok=True)
EXPORTS.mkdir(exist_ok=True)

PROJECT_ID = "white-gate-489512-r8"
DATE_START = "2000-01-01"
DATE_END = "2026-05-30"
TAROKO_BBOX = [121.34526379253053, 24.046021742135874, 121.85149217685861, 24.35767637905926]
TAOYUAN_BBOX = [120.94, 24.83, 121.35, 25.08]
TAOYUAN_URBAN_BBOX = [121.00, 24.88, 121.28, 25.05]


def initialize() -> None:
    ee.Initialize(project=PROJECT_ID)


def rename_l57(image: ee.Image) -> ee.Image:
    return image.select(
        ["SR_B1", "SR_B2", "SR_B3", "SR_B4", "SR_B5", "SR_B7", "QA_PIXEL"],
        ["Blue", "Green", "Red", "NIR", "SWIR1", "SWIR2", "QA_PIXEL"],
    ).copyProperties(image, ["system:time_start"])


def rename_l89(image: ee.Image) -> ee.Image:
    return image.select(
        ["SR_B2", "SR_B3", "SR_B4", "SR_B5", "SR_B6", "SR_B7", "QA_PIXEL"],
        ["Blue", "Green", "Red", "NIR", "SWIR1", "SWIR2", "QA_PIXEL"],
    ).copyProperties(image, ["system:time_start"])


def mask_clouds(image: ee.Image) -> ee.Image:
    qa = image.select("QA_PIXEL")
    cloud = qa.bitwiseAnd(1 << 3).eq(0)
    shadow = qa.bitwiseAnd(1 << 4).eq(0)
    return image.updateMask(cloud.And(shadow))


def scale(image: ee.Image) -> ee.Image:
    optical = image.select(["Blue", "Green", "Red", "NIR", "SWIR1", "SWIR2"]).multiply(0.0000275).add(-0.2).clamp(0, 1)
    return image.addBands(optical, overwrite=True).copyProperties(image, ["system:time_start"])


def add_indices(image: ee.Image) -> ee.Image:
    ndvi = image.normalizedDifference(["NIR", "Red"]).rename("NDVI")
    mndwi = image.normalizedDifference(["Green", "SWIR1"]).rename("MNDWI")
    nbr = image.normalizedDifference(["NIR", "SWIR2"]).rename("NBR")
    return image.addBands([ndvi, mndwi, nbr]).copyProperties(image, ["system:time_start"])


def landsat_collection(aoi: ee.Geometry) -> ee.ImageCollection:
    l5 = ee.ImageCollection("LANDSAT/LT05/C02/T1_L2").filterDate(DATE_START, "2012-12-31").filterBounds(aoi).map(rename_l57)
    l7 = ee.ImageCollection("LANDSAT/LE07/C02/T1_L2").filterDate(DATE_START, DATE_END).filterBounds(aoi).map(rename_l57)
    l8 = ee.ImageCollection("LANDSAT/LC08/C02/T1_L2").filterDate("2013-01-01", DATE_END).filterBounds(aoi).map(rename_l89)
    l9 = ee.ImageCollection("LANDSAT/LC09/C02/T1_L2").filterDate("2021-01-01", DATE_END).filterBounds(aoi).map(rename_l89)
    return l5.merge(l7).merge(l8).merge(l9).map(mask_clouds).map(scale).map(add_indices)


def pixel_area_km2(mask: ee.Image, geometry: ee.Geometry, band: str | None = None, scale_m: int = 30) -> float:
    image = mask.selfMask().multiply(ee.Image.pixelArea())
    key = band or image.bandNames().get(0).getInfo()
    value = image.reduceRegion(
        reducer=ee.Reducer.sum(),
        geometry=geometry,
        scale=scale_m,
        maxPixels=1e10,
        tileScale=4,
    ).get(key).getInfo()
    return (value or 0) / 1_000_000


def annual_index_table(collection: ee.ImageCollection, aoi: ee.Geometry, bands: list[str]) -> pd.DataFrame:
    rows = []
    for year in range(2000, 2027):
        col = collection.filterDate(f"{year}-01-01", f"{year}-12-31")
        n = col.size().getInfo()
        if n == 0:
            rows.append({"year": year, "image_count": n, **{band: np.nan for band in bands}})
            continue
        image = col.select(bands).median()
        stats = image.reduceRegion(
            reducer=ee.Reducer.mean(),
            geometry=aoi,
            scale=100,
            maxPixels=1e9,
            tileScale=4,
        ).getInfo()
        rows.append({"year": year, "image_count": n, **{band: stats.get(band) for band in bands}})
        print(f"{year}: n={n} " + " ".join(f"{band}={stats.get(band):.4f}" for band in bands if stats.get(band) is not None))
    return pd.DataFrame(rows)


def save_task1_and_bonus1(df: pd.DataFrame) -> dict[str, float]:
    df[["year", "NDVI", "image_count"]].rename(columns={"NDVI": "ndvi_median"}).to_csv(
        OUT / "lab1_taroko_annual_ndvi_2000_2026.csv", index=False
    )
    df.to_csv(OUT / "bonus1_taroko_multi_index_2000_2026.csv", index=False)

    valid = df.dropna(subset=["NDVI"])
    years = valid["year"].to_numpy()
    ndvi = valid["NDVI"].to_numpy()
    z = np.polyfit(years, ndvi, 1)

    fig, ax = plt.subplots(figsize=(13, 6))
    ax.plot(years, ndvi, "o-", color="forestgreen", linewidth=2, label="Annual median NDVI")
    ax.plot(years, np.poly1d(z)(years), ":", color="navy", linewidth=2, label=f"Trend: {z[0]:+.5f}/yr")
    ax.axvline(2009, color="darkorange", linestyle="--", linewidth=1.5, label="2009 Morakot")
    ax.axvline(2024, color="crimson", linestyle="--", linewidth=1.8, label="2024 Hualien earthquake")
    ax.set(title="Taroko 26-Year NDVI Time Series (2000-2026)", xlabel="Year", ylabel="Mean NDVI")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "lab1_taroko_annual_ndvi_2000_2026.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(3, 1, figsize=(13, 10), sharex=True)
    settings = [("NDVI", "forestgreen"), ("MNDWI", "steelblue"), ("NBR", "darkorange")]
    slopes = {}
    for ax, (band, color) in zip(axes, settings):
        sub = df.dropna(subset=[band])
        x = sub["year"].to_numpy()
        y = sub[band].to_numpy()
        fit = np.polyfit(x, y, 1)
        slopes[band] = fit[0]
        ax.plot(x, y, "o-", color=color, linewidth=1.8, markersize=4, label=band)
        ax.plot(x, np.poly1d(fit)(x), ":", color="black", linewidth=1.2, label=f"{fit[0]:+.5f}/yr")
        ax.axvline(2009, color="darkorange", linestyle="--", alpha=0.55)
        ax.axvline(2024, color="crimson", linestyle="--", alpha=0.7)
        ax.set_ylabel(band)
        ax.grid(alpha=0.25)
        ax.legend(loc="best", fontsize=8)
    axes[-1].set_xlabel("Year")
    fig.suptitle("Taroko Multi-Index Dashboard (NDVI / MNDWI / NBR, 2000-2026)", fontsize=14)
    fig.tight_layout()
    fig.savefig(OUT / "bonus1_multi_index_dashboard.png", dpi=180)
    plt.close(fig)
    return {"ndvi_slope": z[0], **{f"{k.lower()}_slope": v for k, v in slopes.items()}}


def annual_ndvi_collection(collection: ee.ImageCollection) -> ee.ImageCollection:
    def one_year(y):
        y = ee.Number(y).int()
        start = ee.Date.fromYMD(y, 1, 1)
        end = start.advance(1, "year")
        ndvi = collection.filterDate(start, end).select("NDVI").median()
        time = ee.Image.constant(y).float().rename("time")
        return ndvi.addBands(time).set("system:time_start", start.millis())

    return ee.ImageCollection(ee.List.sequence(2000, 2026).map(one_year))


def save_task2(collection: ee.ImageCollection, aoi: ee.Geometry) -> tuple[ee.Image, dict[str, float]]:
    trend = annual_ndvi_collection(collection).select(["time", "NDVI"]).reduce(ee.Reducer.linearFit())
    slope = trend.select("scale")
    greening = slope.gt(0.001).rename("greening")
    browning = slope.lt(-0.001).rename("browning")
    stable = slope.gte(-0.001).And(slope.lte(0.001)).rename("stable")

    areas = {
        "greening_km2": pixel_area_km2(greening, aoi, "greening"),
        "browning_km2": pixel_area_km2(browning, aoi, "browning"),
        "stable_km2": pixel_area_km2(stable, aoi, "stable"),
    }
    total = sum(areas.values())
    stats = {
        **areas,
        "classified_km2": total,
        "greening_pct": areas["greening_km2"] / total * 100 if total else math.nan,
        "browning_pct": areas["browning_km2"] / total * 100 if total else math.nan,
        "stable_pct": areas["stable_km2"] / total * 100 if total else math.nan,
    }
    pd.DataFrame([stats]).to_csv(OUT / "lab1_taroko_ndvi_trend_stats_2000_2026.csv", index=False)

    try:
        geemap.ee_export_image(
            trend.clip(aoi).toFloat(),
            filename=str(EXPORTS / "taroko_ndvi_trend_26yr.tif"),
            scale=30,
            region=aoi,
            crs="EPSG:32651",
        )
    except Exception as exc:
        (EXPORTS / "taroko_ndvi_trend_26yr_export_note.txt").write_text(
            f"Direct local GeoTIFF download failed; use notebook Drive export task. Error: {exc}\n",
            encoding="utf-8",
        )

    url = slope.clip(aoi).getThumbURL(
        {
            "region": aoi,
            "dimensions": 900,
            "min": -0.01,
            "max": 0.01,
            "palette": ["d73027", "fc8d59", "fee08b", "ffffbf", "d9ef8b", "91cf60", "1a9850"],
        }
    )
    urllib.request.urlretrieve(url, OUT / "lab1_taroko_ndvi_trend_map_2000_2026.png")
    return trend, stats


def save_task3(collection: ee.ImageCollection) -> dict[str, float]:
    aoi = ee.Geometry.Rectangle(TAOYUAN_BBOX)
    urban = ee.Geometry.Rectangle(TAOYUAN_URBAN_BBOX)
    # The full BBOX is used for the occurrence map. Area statistics are computed
    # on the assignment's urbanization corridor to avoid treating broad coastal
    # or agricultural water-like pixels as pond conversion.
    stats_geom = urban
    early = collection.filterDate("2000-01-01", "2006-01-01").select("MNDWI").median().gt(0.1).rename("early_water")
    recent = collection.filterDate("2021-01-01", DATE_END).select("MNDWI").median().gt(0.1).rename("recent_water")
    loss = early.And(recent.Not()).rename("lost_water")
    gain = recent.And(early.Not()).rename("new_water")
    stable = early.And(recent).rename("stable_water")
    freq = ee.ImageCollection(
        ee.List.sequence(2000, 2026).map(
            lambda y: collection.filterDate(
                ee.Date.fromYMD(ee.Number(y).int(), 1, 1),
                ee.Date.fromYMD(ee.Number(y).int(), 1, 1).advance(1, "year"),
            )
            .select("MNDWI")
            .median()
            .gt(0.1)
            .rename("water")
        )
    ).mean().rename("water_frequency")

    stats = {
        "early_water_km2": pixel_area_km2(early.rename("early_water"), stats_geom, "early_water"),
        "lost_water_km2": pixel_area_km2(loss, stats_geom, "lost_water"),
        "new_water_km2": pixel_area_km2(gain, stats_geom, "new_water"),
        "recent_water_km2": pixel_area_km2(recent.rename("recent_water"), stats_geom, "recent_water"),
        "stable_water_km2": pixel_area_km2(stable, stats_geom, "stable_water"),
    }
    stats["net_change_km2"] = stats["recent_water_km2"] - stats["early_water_km2"]

    with open(DATA / "taoyuan_ponds_223.geojson", encoding="utf-8") as f:
        ponds = json.load(f)
    features = [ee.Feature(ee.Geometry.Point(feat["geometry"]["coordinates"]), feat.get("properties", {})) for feat in ponds["features"]]
    ponds_fc = ee.FeatureCollection(features)
    samples = recent.unmask(0).sampleRegions(collection=ponds_fc, scale=30)
    detected = samples.filter(ee.Filter.eq("recent_water", 1)).size().getInfo()
    total = ponds_fc.size().getInfo()
    stats.update({
        "known_ponds": total,
        "mndwi_detected": detected,
        "detection_rate_pct": detected / total * 100,
        "aoi_note": "area statistics use Taoyuan urbanization corridor BBOX; full BBOX retained for water-frequency map",
    })
    pd.DataFrame([stats]).to_csv(OUT / "lab2_taoyuan_pond_change_stats.csv", index=False)

    url = freq.clip(aoi).getThumbURL({"region": aoi, "dimensions": 900, "min": 0, "max": 1, "palette": ["ffffff", "bde0fe", "4895ef", "023e8a"]})
    urllib.request.urlretrieve(url, OUT / "lab2_taoyuan_water_frequency.png")
    change_vis = (
        stable.selfMask().visualize(palette=["0000FF"])
        .blend(gain.selfMask().visualize(palette=["00FF00"]))
        .blend(loss.selfMask().visualize(palette=["FF0000"]))
    )
    url = change_vis.clip(urban).getThumbURL({"region": urban, "dimensions": 900})
    urllib.request.urlretrieve(url, OUT / "lab2_taoyuan_pond_change_map.png")
    print("Task 3 outputs saved", flush=True)
    return stats


def save_task4(collection: ee.ImageCollection, aoi: ee.Geometry) -> dict[str, float]:
    baseline = collection.filterDate("2020-01-01", "2024-03-31").select("NDVI").median()
    impact = collection.filterDate("2024-04-01", "2024-12-31").select("NDVI").median()
    recovery = collection.filterDate("2025-06-01", DATE_END).select("NDVI").median()
    impact_mag = baseline.subtract(impact)
    ratio = recovery.subtract(impact).divide(impact_mag.max(0.01)).clamp(0, 1.5).rename("recovery_ratio")
    masked = ratio.updateMask(impact_mag.gt(0.1))
    non = masked.lt(0.3).rename("non_recovery")
    partial = masked.gte(0.3).And(masked.lt(0.8)).rename("partial")
    strong = masked.gte(0.8).rename("strong")
    impacted = masked.mask().rename("impacted")

    areas = {
        "impacted_km2": pixel_area_km2(impacted, aoi, "impacted"),
        "non_recovery_km2": pixel_area_km2(non, aoi, "non_recovery"),
        "partial_km2": pixel_area_km2(partial, aoi, "partial"),
        "strong_km2": pixel_area_km2(strong, aoi, "strong"),
    }
    stats = masked.reduceRegion(ee.Reducer.mean(), aoi, 30, maxPixels=1e10, tileScale=4).getInfo()
    impacted_total = areas["impacted_km2"]
    out = {
        **areas,
        "mean_recovery_ratio": stats.get("recovery_ratio"),
        "strong_recovery_pct": areas["strong_km2"] / impacted_total * 100 if impacted_total else math.nan,
        "partial_recovery_pct": areas["partial_km2"] / impacted_total * 100 if impacted_total else math.nan,
        "non_recovery_pct": areas["non_recovery_km2"] / impacted_total * 100 if impacted_total else math.nan,
    }
    pd.DataFrame([out]).to_csv(OUT / "lab3_taroko_resilience_stats.csv", index=False)
    url = masked.clip(aoi).getThumbURL({"region": aoi, "dimensions": 900, "min": 0, "max": 1.2, "palette": ["8B0000", "FF4500", "FFD700", "90EE90", "228B22"]})
    urllib.request.urlretrieve(url, OUT / "lab3_taroko_resilience_map.png")
    print("Task 4 outputs saved", flush=True)
    return out


def s2_collection(aoi: ee.Geometry) -> ee.ImageCollection:
    def mask_s2(image):
        scl = image.select("SCL")
        return image.updateMask(scl.gte(4).And(scl.lte(7)))

    def add_ndvi(image):
        return image.addBands(image.normalizedDifference(["B8", "B4"]).rename("NDVI_S2")).copyProperties(image, ["system:time_start"])

    return (
        ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED")
        .filterBounds(aoi)
        .filterDate("2017-04-01", DATE_END)
        .filter(ee.Filter.lt("CLOUDY_PIXEL_PERCENTAGE", 30))
        .map(mask_s2)
        .map(add_ndvi)
    )


def save_bonus2(collection: ee.ImageCollection, aoi: ee.Geometry) -> None:
    frames = []
    palette = ["7f3b08", "f6e8c3", "5aae61", "00441b"]
    events = {2009: "Morakot", 2015: "Soudelor", 2024: "Earthquake"}
    for year in range(2000, 2027):
        image = collection.filterDate(f"{year}-01-01", f"{year}-12-31").select("NDVI").median()
        url = image.clip(aoi).getThumbURL({"region": aoi, "dimensions": 520, "min": 0, "max": 0.85, "palette": palette})
        with urllib.request.urlopen(url, timeout=120) as response:
            img = Image.open(io.BytesIO(response.read())).convert("RGB")
        draw = ImageDraw.Draw(img)
        label = f"{year}" + (f"  {events[year]}" if year in events else "")
        draw.rectangle([8, 8, 250, 42], fill=(0, 0, 0))
        draw.text((16, 17), label, fill=(255, 255, 255))
        draw.rectangle([8, 470, 220, 508], fill=(0, 0, 0))
        draw.text((16, 480), "NDVI low -> high", fill=(255, 255, 255))
        frames.append(img)
        print(f"GIF frame {year}")
    frames[0].save(
        OUT / "bonus2_taroko_ndvi_26yr_timelapse.gif",
        save_all=True,
        append_images=frames[1:],
        duration=800,
        loop=0,
        optimize=True,
    )


def save_bonus3(landsat: ee.ImageCollection, s2: ee.ImageCollection, aoi: ee.Geometry, slope: ee.Image) -> dict[str, float]:
    rows = []
    for year in range(2017, 2027):
        l_img = landsat.filterDate(f"{year}-01-01", f"{year}-12-31").select("NDVI").median()
        s_col = s2.filterDate(f"{year}-01-01", f"{year}-12-31")
        l_val = l_img.reduceRegion(ee.Reducer.mean(), aoi, 100, maxPixels=1e9, tileScale=4).get("NDVI").getInfo()
        s_val = None
        if s_col.size().getInfo():
            s_val = s_col.select("NDVI_S2").median().reduceRegion(ee.Reducer.mean(), aoi, 100, maxPixels=1e9, tileScale=4).get("NDVI_S2").getInfo()
        rows.append({"year": year, "landsat_ndvi": l_val, "s2_ndvi": s_val})
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "bonus3_cross_sensor_annual_ndvi.csv", index=False)
    valid = df.dropna()
    x = valid["landsat_ndvi"].to_numpy()
    y = valid["s2_ndvi"].to_numpy()
    fit = np.polyfit(x, y, 1)
    yhat = np.poly1d(fit)(x)
    r2 = 1 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2)
    fig, ax = plt.subplots(figsize=(6.5, 6))
    ax.scatter(x, y, s=55, color="#2E8B57")
    for _, row in valid.iterrows():
        ax.annotate(str(int(row["year"])), (row["landsat_ndvi"], row["s2_ndvi"]), fontsize=8, xytext=(3, 3), textcoords="offset points")
    xs = np.linspace(x.min(), x.max(), 100)
    ax.plot(xs, np.poly1d(fit)(xs), color="navy", label=f"R2 = {r2:.3f}")
    ax.set(xlabel="Landsat annual mean NDVI", ylabel="Sentinel-2 annual mean NDVI", title="Cross-Sensor NDVI Consistency (2017-2026)")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "bonus3_cross_sensor_scatter.png", dpi=180)
    plt.close(fig)

    l_pre = landsat.filterDate("2023-01-01", "2024-03-31").select("NDVI").median()
    l_post = landsat.filterDate("2024-04-01", "2025-03-31").select("NDVI").median()
    s_pre = s2.filterDate("2023-01-01", "2024-03-31").select("NDVI_S2").median().rename("NDVI")
    s_post = s2.filterDate("2024-04-01", "2025-03-31").select("NDVI_S2").median().rename("NDVI")
    l_damage = l_post.subtract(l_pre).lt(-0.15).rename("landsat_damage")
    s_damage = s_post.subtract(s_pre).lt(-0.15).rename("s2_damage")
    damage = {
        "landsat_damage_km2": pixel_area_km2(l_damage, aoi, "landsat_damage", 30),
        "s2_damage_km2": pixel_area_km2(s_damage, aoi, "s2_damage", 10),
        "r2": r2,
    }
    damage["s2_minus_landsat_km2"] = damage["s2_damage_km2"] - damage["landsat_damage_km2"]
    pd.DataFrame([damage]).to_csv(OUT / "bonus3_damage_area_comparison.csv", index=False)

    hotspot = slope.lt(-0.005).selfMask()
    l_delta = l_post.subtract(l_pre).rename("landsat_delta")
    s_delta = s_post.subtract(s_pre).rename("s2_delta")
    l_vis = l_delta.visualize(min=-0.3, max=0.1, palette=["d73027", "fc8d59", "ffffbf", "91cf60", "1a9850"])
    s_vis = s_delta.visualize(min=-0.3, max=0.1, palette=["d73027", "fc8d59", "ffffbf", "91cf60", "1a9850"])
    hot_vis = hotspot.visualize(palette=["000000"])
    url = l_vis.blend(s_vis.updateMask(ee.Image.constant(0.45))).blend(hot_vis).clip(aoi).getThumbURL({"region": aoi, "dimensions": 900})
    urllib.request.urlretrieve(url, OUT / "bonus3_hotspot_zoom_comparison.png")
    print("Bonus 3 outputs saved", flush=True)
    return damage


def main() -> None:
    initialize()
    taroko = ee.Geometry.Rectangle(TAROKO_BBOX)
    taoyuan = ee.Geometry.Rectangle(TAOYUAN_BBOX)
    landsat_taroko = landsat_collection(taroko)
    landsat_taoyuan = landsat_collection(taoyuan)

    summary: dict[str, float] = {
        "landsat_taroko_images": landsat_taroko.size().getInfo(),
        "landsat_taoyuan_images": landsat_taoyuan.size().getInfo(),
    }
    multi = annual_index_table(landsat_taroko, taroko, ["NDVI", "MNDWI", "NBR"])
    summary.update(save_task1_and_bonus1(multi))
    trend, task2 = save_task2(landsat_taroko, taroko)
    summary.update({f"task2_{k}": v for k, v in task2.items()})
    task3 = save_task3(landsat_taoyuan)
    summary.update({f"task3_{k}": v for k, v in task3.items()})
    task4 = save_task4(landsat_taroko, taroko)
    summary.update({f"task4_{k}": v for k, v in task4.items()})
    save_bonus2(landsat_taroko, taroko)
    s2 = s2_collection(taroko)
    summary["sentinel2_taroko_images"] = s2.size().getInfo()
    bonus3 = save_bonus3(landsat_taroko, s2, taroko, trend.select("scale"))
    summary.update({f"bonus3_{k}": v for k, v in bonus3.items()})
    with open(OUT / "homework_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
