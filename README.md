# 第 14 週作業 — ARIA v9.5 Resilience Monitor

國立臺灣大學遙測與空間資訊分析  
Week 14 Homework：Landsat 長期趨勢、桃園埤塘消失與植被韌性監測

> 2026-06-01 遙測 QA 修訂：只保留四個核心任務，移除不夠穩定的延伸圖表與動畫，讓繳交包聚焦在 rubric 主體。

## 交付檔案

| 路徑 | 說明 |
|---|---|
| `Homework-Week14.md` | Google Drive 作業規格備份 |
| `notebooks/Week14_ARIA_v95_張育憲_Homework.ipynb` | 主要 homework notebook（core-only） |
| `notebooks/Week14_ARIA_v95_張育憲_Homework_executed.ipynb` | 已執行並保留輸出的繳交版 notebook |
| `reports/Week14_ARIA_v95_張育憲_Homework_executed.html` | executed notebook HTML 預覽 |
| `scripts/build_homework_outputs.py` | 可重跑的 GEE 產出腳本 |
| `data/taoyuan_ponds_223.geojson` | 老師提供的 223 口已知埤塘驗證點 |
| `exports/taroko_ndvi_trend_26yr.tif` | Task 2 NDVI trend GeoTIFF（EPSG:32651, 30 m） |

## Rubric 對應

| 項目 | 成果 |
|---|---|
| Task 1 | Landsat L5/L7/L8/L9 band harmonization、C2 L2 scale factor、QA_PIXEL cloud/shadow mask、2000–2026 annual NDVI 趨勢圖 |
| Task 2 | `ee.Reducer.linearFit()` 逐像素 NDVI slope map、greening/browning/stable 面積統計、GeoTIFF export |
| Task 3 | 桃園 MNDWI water frequency、early vs recent pond change map、面積估算、223 口埤塘 detection rate |
| Task 4 | 2024 地震 recovery ratio map、恢復分級統計、300–500 字 integration summary |

## 遙測 QA 裁決

- **保留**：Landsat harmonization、QA_PIXEL 遮罩、年度 median composite、NDVI linear trend、MNDWI 埤塘偵測、recovery ratio。這些都直接對應作業核心 rubric。
- **修訂**：移除三項延伸內容與相關輸出，避免主題發散；繳交版只保留四個核心任務。

## 主要結果

| 指標 | 結果 |
|---|---:|
| Taroko Landsat images | 882 |
| 26 年 NDVI trend | +0.00278 NDVI/year |
| Greening / browning / stable | 82.7% / 4.7% / 12.6% |
| Taoyuan early water-like area | 43.87 km2 |
| Taoyuan recent water-like area | 40.90 km2 |
| Taoyuan net water change | -2.97 km2 |
| 223 ponds MNDWI detection rate | 199/223 = 89.2% |
| Taroko impacted area | 91.65 km2 |
| Mean recovery ratio | 0.499 |
| Strong / partial / non-recovery | 26.7% / 32.9% / 40.5% |

## 輸出檔

| 路徑 | 說明 |
|---|---|
| `outputs/lab1_taroko_annual_ndvi_2000_2026.png` | Task 1 annual NDVI trend |
| `outputs/lab1_taroko_ndvi_trend_map_2000_2026.png` | Task 2 NDVI slope map |
| `outputs/lab1_taroko_ndvi_trend_stats_2000_2026.csv` | Task 2 greening/browning/stable 統計 |
| `outputs/lab2_taoyuan_water_frequency.png` | Task 3 26-year water frequency |
| `outputs/lab2_taoyuan_pond_change_map.png` | Task 3 lost/new/stable water map |
| `outputs/lab2_taoyuan_pond_change_stats.csv` | Task 3 面積與 detection rate |
| `outputs/lab3_taroko_resilience_map.png` | Task 4 recovery ratio map |
| `outputs/lab3_taroko_resilience_stats.csv` | Task 4 recovery class statistics |
| `outputs/homework_summary.json` | 結果摘要 |

## 重跑方式

```bash
python3 scripts/check_gee_week14.py
python3 scripts/build_homework_outputs.py
jupyter nbconvert --to notebook --execute notebooks/Week14_ARIA_v95_張育憲_Homework.ipynb \
  --output Week14_ARIA_v95_張育憲_Homework_executed.ipynb --output-dir notebooks
jupyter nbconvert --to html notebooks/Week14_ARIA_v95_張育憲_Homework_executed.ipynb \
  --output Week14_ARIA_v95_張育憲_Homework_executed.html --output-dir reports
```

## 備註

- GEE project：`white-gate-489512-r8`。
- 2026 年資料以 2026-05-30 可取得影像為準，屬 partial year。
- 桃園面積統計使用作業指定 urbanization corridor BBOX；full Taoyuan BBOX 保留用於 water-frequency map。
- 未使用 Gemini、外部 LLM、Nano Banana 或圖像生成 API。
