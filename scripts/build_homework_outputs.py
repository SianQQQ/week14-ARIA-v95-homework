from __future__ import annotations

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


def scale_reflectance(image: ee.Image) -> ee.Image:
    optical = image.select(["Blue", "Green", "Red", "NIR", "SWIR1", "SWIR2"]).multiply(0.0000275).add(-0.2).clamp(0, 1)
    return image.addBands(optical, overwrite=True).copyProperties(image, ["system:time_start"])


def add_indices(image: ee.Image) -> ee.Image:
    ndvi = image.normalizedDifference(["NIR", "Red"]).rename("NDVI")
    mndwi = image.normalizedDifference(["Green", "SWIR1"]).rename("MNDWI")
    return image.addBands([ndvi, mndwi]).copyProperties(image, ["system:time_start"])


def landsat_collection(aoi: ee.Geometry) -> ee.ImageCollection:
    l5 = ee.ImageCollection("LANDSAT/LT05/C02/T1_L2").filterDate(DATE_START, "2012-12-31").filterBounds(aoi).map(rename_l57)
    l7 = ee.ImageCollection("LANDSAT/LE07/C02/T1_L2").filterDate(DATE_START, DATE_END).filterBounds(aoi).map(rename_l57)
    l8 = ee.ImageCollection("LANDSAT/LC08/C02/T1_L2").filterDate("2013-01-01", DATE_END).filterBounds(aoi).map(rename_l89)
    l9 = ee.ImageCollection("LANDSAT/LC09/C02/T1_L2").filterDate("2021-01-01", DATE_END).filterBounds(aoi).map(rename_l89)
    return l5.merge(l7).merge(l8).merge(l9).map(mask_clouds).map(scale_reflectance).map(add_indices)


def pixel_area_km2(mask: ee.Image, geometry: ee.Geometry, band: str, scale_m: int = 30) -> float:
    value = (
        mask.selfMask()
        .multiply(ee.Image.pixelArea())
        .reduceRegion(
            reducer=ee.Reducer.sum(),
            geometry=geometry,
            scale=scale_m,
            maxPixels=1e10,
            tileScale=4,
        )
        .get(band)
        .getInfo()
    )
    return (value or 0) / 1_000_000


def annual_ndvi_table(collection: ee.ImageCollection, aoi: ee.Geometry) -> pd.DataFrame:
    rows = []
    for year in range(2000, 2027):
        col = collection.filterDate(f"{year}-01-01", f"{year}-12-31")
        n = col.size().getInfo()
        if n == 0:
            rows.append({"year": year, "ndvi_median": np.nan, "image_count": n})
            continue
        image = col.select("NDVI").median()
        value = (
            image.reduceRegion(
                reducer=ee.Reducer.mean(),
                geometry=aoi,
                scale=100,
                maxPixels=1e9,
                tileScale=4,
            )
            .get("NDVI")
            .getInfo()
        )
        rows.append({"year": year, "ndvi_median": value, "image_count": n})
        print(f"{year}: n={n} NDVI={value:.4f}", flush=True)
    return pd.DataFrame(rows)


def save_task1(df: pd.DataFrame) -> dict[str, float]:
    df.to_csv(OUT / "lab1_taroko_annual_ndvi_2000_2026.csv", index=False)
    valid = df.dropna(subset=["ndvi_median"])
    years = valid["year"].to_numpy()
    ndvi = valid["ndvi_median"].to_numpy()
    fit = np.polyfit(years, ndvi, 1)

    fig, ax = plt.subplots(figsize=(13, 6))
    ax.plot(years, ndvi, "o-", color="forestgreen", linewidth=2, label="Annual median NDVI")
    ax.plot(years, np.poly1d(fit)(years), ":", color="navy", linewidth=2, label=f"Trend: {fit[0]:+.5f}/yr")
    ax.axvline(2009, color="darkorange", linestyle="--", linewidth=1.5, label="2009 Morakot")
    ax.axvline(2024, color="crimson", linestyle="--", linewidth=1.8, label="2024 Hualien earthquake")
    ax.set(title="Taroko 26-Year NDVI Time Series (2000-2026)", xlabel="Year", ylabel="Mean NDVI")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "lab1_taroko_annual_ndvi_2000_2026.png", dpi=180)
    plt.close(fig)
    return {"ndvi_slope_per_year": float(fit[0]), "ndvi_total_change_26yr": float(fit[0] * 26)}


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

    geemap.ee_export_image(
        trend.clip(aoi).toFloat(),
        filename=str(EXPORTS / "taroko_ndvi_trend_26yr.tif"),
        scale=30,
        region=aoi,
        crs="EPSG:32651",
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
    print("Task 2 outputs saved", flush=True)
    return trend, stats


def save_task3(collection: ee.ImageCollection) -> dict[str, float | str]:
    aoi = ee.Geometry.Rectangle(TAOYUAN_BBOX)
    urban = ee.Geometry.Rectangle(TAOYUAN_URBAN_BBOX)
    early = collection.filterDate("2000-01-01", "2006-01-01").select("MNDWI").median().gt(0.1).rename("early_water")
    recent = collection.filterDate("2021-01-01", DATE_END).select("MNDWI").median().gt(0.1).rename("recent_water")
    loss = early.And(recent.Not()).rename("lost_water")
    gain = recent.And(early.Not()).rename("new_water")
    stable = early.And(recent).rename("stable_water")

    stats = {
        "early_water_km2": pixel_area_km2(early, urban, "early_water"),
        "lost_water_km2": pixel_area_km2(loss, urban, "lost_water"),
        "new_water_km2": pixel_area_km2(gain, urban, "new_water"),
        "recent_water_km2": pixel_area_km2(recent, urban, "recent_water"),
        "stable_water_km2": pixel_area_km2(stable, urban, "stable_water"),
    }
    stats["net_change_km2"] = stats["recent_water_km2"] - stats["early_water_km2"]

    with open(DATA / "taoyuan_ponds_223.geojson", encoding="utf-8") as f:
        ponds = json.load(f)
    ponds_fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point(feat["geometry"]["coordinates"]), feat.get("properties", {})) for feat in ponds["features"]])
    samples = recent.unmask(0).sampleRegions(collection=ponds_fc, scale=30)
    detected = samples.filter(ee.Filter.eq("recent_water", 1)).size().getInfo()
    total = ponds_fc.size().getInfo()
    stats.update(
        {
            "known_ponds": total,
            "mndwi_detected": detected,
            "detection_rate_pct": detected / total * 100,
            "aoi_note": "area statistics use Taoyuan urbanization corridor BBOX; full BBOX retained for water-frequency map",
        }
    )
    pd.DataFrame([stats]).to_csv(OUT / "lab2_taoyuan_pond_change_stats.csv", index=False)

    water_frequency = ee.ImageCollection(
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
    ).mean()
    url = water_frequency.clip(aoi).getThumbURL({"region": aoi, "dimensions": 900, "min": 0, "max": 1, "palette": ["ffffff", "bde0fe", "4895ef", "023e8a"]})
    urllib.request.urlretrieve(url, OUT / "lab2_taoyuan_water_frequency.png")

    change_vis = stable.selfMask().visualize(palette=["0000FF"]).blend(gain.selfMask().visualize(palette=["00FF00"])).blend(loss.selfMask().visualize(palette=["FF0000"]))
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
    mean_ratio = masked.reduceRegion(ee.Reducer.mean(), aoi, 30, maxPixels=1e10, tileScale=4).get("recovery_ratio").getInfo()
    impacted_total = areas["impacted_km2"]
    stats = {
        **areas,
        "mean_recovery_ratio": mean_ratio,
        "strong_recovery_pct": areas["strong_km2"] / impacted_total * 100 if impacted_total else math.nan,
        "partial_recovery_pct": areas["partial_km2"] / impacted_total * 100 if impacted_total else math.nan,
        "non_recovery_pct": areas["non_recovery_km2"] / impacted_total * 100 if impacted_total else math.nan,
    }
    pd.DataFrame([stats]).to_csv(OUT / "lab3_taroko_resilience_stats.csv", index=False)
    url = masked.clip(aoi).getThumbURL({"region": aoi, "dimensions": 900, "min": 0, "max": 1.2, "palette": ["8B0000", "FF4500", "FFD700", "90EE90", "228B22"]})
    urllib.request.urlretrieve(url, OUT / "lab3_taroko_resilience_map.png")
    print("Task 4 outputs saved", flush=True)
    return stats


def main() -> None:
    initialize()
    taroko = ee.Geometry.Rectangle(TAROKO_BBOX)
    taoyuan = ee.Geometry.Rectangle(TAOYUAN_BBOX)
    landsat_taroko = landsat_collection(taroko)
    landsat_taoyuan = landsat_collection(taoyuan)

    summary: dict[str, float | str] = {
        "landsat_taroko_images": landsat_taroko.size().getInfo(),
        "landsat_taoyuan_images": landsat_taoyuan.size().getInfo(),
    }
    summary.update(save_task1(annual_ndvi_table(landsat_taroko, taroko)))
    _, task2 = save_task2(landsat_taroko, taroko)
    summary.update(task2)
    summary.update(save_task3(landsat_taoyuan))
    summary.update(save_task4(landsat_taroko, taroko))

    with open(OUT / "homework_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
