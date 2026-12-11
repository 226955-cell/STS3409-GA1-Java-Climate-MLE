# Data Dictionary: Java Island Daily Climate Dataset (1964–2014)

## 1. Dataset Overview

* **Cleaned File:** `data/indonesia_java_climate_1964_2014.csv`
* **Cleaning Script:** `scripts/clean_data_java.R`
* **Study Area:** Java Island, Indonesia
  * **Query Bounding Box:** `106.00°E, 8.80°S, 114.30°E, 6.00°S` (`106, -8.8, 114.3, -6`)
  * **Effective Land Grid Box:** `106.125°E, 8.625°S, 114.125°E, 6.125°S` (ocean grids excluded automatically by GLDAS)
* **Temporal Coverage:** `1964-01-01` to `2014-12-30` (51 years, daily continuous)
* **Sample Size:** `n = 18,627` observations (0 missing calendar days, 0 `NA` values, 0 non-positive values)
* **Data Source:** NASA Global Land Data Assimilation System (GLDAS) Catchment Land Surface Model L4 Daily 0.25° × 0.25° V2.0 (`GLDAS_CLSM025_D v2.0`), retrieved via NASA Giovanni (`Time Series, Area-Averaged`).

---

## 2. Variable Definitions

| Column Name | Data Type | Units | Raw NASA Variable & Conversion | Description | Observed Range (Mean ± SD) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `date` | Date (`YYYY-MM-DD`) | — | `time` (parsed to ISO Date) | Calendar date of daily observation (`1964-01-01` to `2014-12-30`). | 18,627 consecutive days |
| `year` | Integer | Year | Derived from `date` | Calendar year (used for annual maxima/minima extraction). | `1964` – `2014` |
| `month` | Integer | Month | Derived from `date` | Calendar month (`1` = January to `12` = December). | `1` – `12` |
| `season` | Categorical (String) | — | Derived from `month` | Java Island Southern Hemisphere monsoon regime (see Section 3). | 3 levels |
| `sw_rad_wm2` | Numeric (Double) | W/m² | `SWdown_f_tavg` (no conversion) | Area-averaged daily downward shortwave solar radiation flux at the surface. | `105.13` – `348.50` (`207.71 ± 27.70`) |
| `evap_mm_day` | Numeric (Double) | mm/day | `Evap_tavg` × `86400` (`kg m⁻² s⁻¹` → `mm/day`) | Area-averaged daily total land-surface evapotranspiration. | `1.88` – `12.05` (`4.56 ± 1.19`) |
| `qair_g_kg` | Numeric (Double) | g/kg | `Qair_f_tavg` × `1000` (`kg kg⁻¹` → `g/kg`) | Area-averaged daily near-surface atmospheric specific humidity. | `14.19` – `20.79` (`17.14 ± 0.72`) |

---

## 3. Monsoon Season Classification (`season`)

Because Java Island lies in the Southern Hemisphere with distinct monsoonal precipitation and moisture regimes, daily observations are stratified into three climatological periods to address temporal dependence and seasonality during MLE modeling:

| Season Label | Months Included | Day Count (`n`) | Dominant Climatological Characteristics |
| :--- | :--- | :---: | :--- |
| `Wet Season (NW Monsoon)` | Nov, Dec, Jan, Feb, Mar | 7,713 | Heavy cloud cover, lower shortwave radiation, high moisture availability and peak evapotranspiration. |
| `Dry Season (SE Monsoon)` | May, Jun, Jul, Aug, Sep | 7,803 | Clear skies, peak shortwave radiation, moisture-limited land surface and lower evapotranspiration. |
| `Transition` | Apr, Oct | 3,111 | Inter-monsoon transition periods between wet and dry regimes. |

---

## 4. Processing & Quality Control Notes

1. **Raw Source Files (stored in `data/raw/`):**
   * `g4.areaAvgTimeSeries.GLDAS_CLSM025_D_2_0_SWdown_f_tavg.19640101-20141230.106E_8S_114E_6S.csv`
   * `g4.areaAvgTimeSeries.GLDAS_CLSM025_D_2_0_Evap_tavg.19640101-20141230.106E_8S_114E_6S.csv`
   * `g4.areaAvgTimeSeries.GLDAS_CLSM025_D_2_0_Qair_f_tavg.19640101-20141230.106E_8S_114E_6S.csv`
2. **Metadata & Fill Value Handling:** The 8-line Giovanni metadata header is skipped programmatically; NASA fill values (`-9999`) are screened and converted to `NA` (0 fill values detected across all 3 variables).
3. **Numerical Stability:** Unit conversions (`× 86400` for evapotranspiration and `× 1000` for specific humidity) rescale raw flux values (`~10⁻⁵` and `~10⁻²`) to order `10⁰–10¹`, preventing ill-conditioned Hessian/Fisher Information matrices during `optim()` MLE estimation.

---

## 5. Data Citations

* Li, B., Beaudoing, H., Rodell, M., & NASA/GSFC/HSL. (2018). *GLDAS Catchment Land Surface Model L4 daily 0.25 x 0.25 degree V2.0* (`GLDAS_CLSM025_D`) [Data set]. Goddard Earth Sciences Data and Information Services Center (GES DISC). https://doi.org/10.5067/LYHA9088MFWQ
* Acker, J. G., & Leptoukh, G. (2007). Online analysis enhances use of NASA Earth science data. *Eos, Transactions American Geophysical Union*, 88(2), 14–17. https://doi.org/10.1029/2007EO020003
* Rodell, M., et al. (2004). The Global Land Data Assimilation System. *Bulletin of the American Meteorological Society*, 85(3), 381–394. https://doi.org/10.1175/BAMS-85-3-381
