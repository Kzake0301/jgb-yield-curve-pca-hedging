# jgb-yield-curve-pca-hedging
JGB yield curve cubic spline interpolation, PCA decomposition &amp; out-of-sample factor hedging (2000–2026)
# JGB Yield Curve Construction, PCA & Factor Hedging

An empirical fixed-income research project in **R** analyzing **322 monthly Japanese Government Bond (JGB) yield curves** (Jan 2000 – Oct 2026; Ministry of Finance & Bank of Japan data) across four monetary policy regimes: **Pre-YCC, Strict YCC, YCC Loosening, and Post-Exit**.

Completed for the **Fixed Income Securities** course (MSc in Finance, **National Taiwan University**), co-authored with Pham Minh Tam and Nguyen Minh Ngoc.

---

## Key Empirical Findings

### Part 1 — Yield Curve Construction & Excess Returns
- **Natural Cubic Spline Interpolation:** Fitting 6 benchmark nodes (1, 2, 3, 5, 7, 10Y) reproduces held-out 4Y, 6Y, 8Y, and 9Y yields within **1.36–2.38 bp RMSE** across 322 months, outperforming default not-a-knot splines (**3.12–3.67 bp** on 8Y/9Y).
- **Regime-Dependent Returns:** Under Strict YCC (Oct 2016 – Nov 2022), annualized 10Y volatility halved (**3.52% → 1.70%**). After YCC exit (Apr 2024 – Oct 2026), 10Y excess returns dropped to **−5.37% p.a.** as yields normalized.

### Part 2 — PCA Factor Decomposition & Out-of-Sample Hedging
- **Three-Factor Structure (99.79% of Total Variance):** Eigen decomposition of the annualized $10 \times 10$ excess return covariance matrix yields:
  - **Level (F1):** **96.43%** variance (Sharpe **0.40**)
  - **Slope (F2):** **2.44%** variance (Sharpe **−0.09**)
  - **Curvature (F3):** **0.92%** variance (Sharpe **0.24**)
- **Regime Stability:** Factor loadings remain stable across BOJ policy regimes (F1 explains **96.0%–97.4%** in every sub-period) — YCC compressed shock magnitude rather than altering curve-movement shapes.
- **Out-of-Sample 2-Factor Hedge (Dec 2022 – Oct 2026):** Using Pre-YCC loadings to hedge a short **¥100 5Y zero** position:

| Hedge Strategy | OOS P&L Volatility (¥ p.a.) | Reduction vs. Unhedged |
| :--- | :---: | :---: |
| Unhedged Short 5Y | **¥1.79** | — |
| Level Only (10Y) | **¥0.70** | −61% |
| Level + Slope (1Y & 10Y) | **¥1.05** | −41% *(curvature mismatch)* |
| **Level + Slope (4Y & 6Y)** | **¥0.11** | **−94%** |

---

## Visual Highlights
<img width="1260" height="600" alt="04_pca_factor_loadings_regimes png" src="https://github.com/user-attachments/assets/d526e3db-f3bb-4976-89f0-9e18f6ff1ee4" />
<img width="1200" height="640" alt="03_pca_factor_curveloadings_full png" src="https://github.com/user-attachments/assets/6f3dce19-54b4-4516-99cf-da80f9e443c1" />
<img width="1260" height="800" alt="02_jgb_excess_returns_regimes png" src="https://github.com/user-attachments/assets/01e01edd-e033-454b-93a0-5d7b756ee62f" />
<img width="1200" height="800" alt="01_jgb_yield_curve_spline png" src="https://github.com/user-attachments/assets/9cdf2024-eeb1-4bcc-8f1c-a7dd21e3d543" />


---

## Repository Structure
```text
├── src/        # R script for spline interpolation, PCA & OOS factor hedging
├── data/       # Monthly JGB yields, BOJ call rate & 321x10 excess return matrix
├── figures/    # Yield curve, regime return & PCA loading plots
└── report/     # Full Part 1 & Part 2 research reports (PDF)
