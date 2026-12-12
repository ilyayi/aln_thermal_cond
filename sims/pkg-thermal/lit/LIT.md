# Literature cross-check (2026-10-30, two search agents; [2nd] = snippet/secondary)

## Where heat gets stuck
- GPU->HBM coupling via TIM/spreader dominates; Si->glass/FR4 interposer changes HBM by <=2.5 C (Karfakis UCLA, nanocad j84).
- Samsung ECTC 2026 [2nd]: TCB->hybrid bonding cuts HBM internal R 12-13%, total only 3.5% (air)/7.7% (liquid).
- IBM ubump+UF: 8.0/15.5/19.0 K mm2/W at 50/71/100 um pitch [2nd] (Colgan). NCF ~0.2 W/mK "thermal barrier" (JSTS).
- Hybrid-bond W2W stack (2x500nm SiO2 + 2x120nm SiCN): 1.2 K mm2/W, 0.8 from oxide [2nd, imec].
- Bonded oxide interface itself small: Zandavi JAP 136,155303 (2024) R_bond < 0.055 K mm2/W; PKU arXiv 2601.03106 TBC > 150 MW/m2K.
- imec: BEOL may become dominant R in advanced packages; via layers carry 86% of BEOL R; SiO2 1.15, OSG 0.3 W/mK.
- Koroglu & Pop EDL 2023: 4 um 9-level BEOL keff 3.4 (SiO2) / 6.9 (hBN) / 150 (AlN).
- Measured BEOL k_eff 0.64-1 W/mK (logic, many levels; arXiv 2508.07740, 2609.20379); metal/dielectric TBR 2.5-6.5e-8 m2K/W, ignoring it overestimates k ~40%.
- Thermal TSV: liner 0.5->3 um shifts peak dT up to 11% (~4 C) (Xu, Pavlidis, De Micheli DATE 2011). IBM: TSVs help only at small pitch + aligned + through BEOL (Wakil/Colgan/Chen TCPMT 2011).
- No AlN/BN TSV-liner thermal study found (only stress studies; patent US9337078).
- BSPDN hotspot +14 C (imec IEDM 2024); thinned die <50 um -> hotter confined hot spots (imec DRAM-on-logic).
- MDPI Electronics 14,2682: HB cuts jn-jn R 22.8-47%, >=20% Cu coverage recommended; HBM R rises sharply >12-high.

## AlN film / interface data
- Cross-plane k sputtered on Si: 100nm 18.7, 300nm 25.5, 647nm 51, 1156nm 124 W/mK (Perez/Kummel/Goodson ACS Nano 2023); 157nm 19, 490nm 43, 707nm 80 (Song JAP 2022); <300nm on SiO2 up to 92 if c-axis textured, <25 weakly textured (Vaziri AFM 2025).
- In-plane: sub-300nm 2.5-9 W/mK (Vaziri); 490-733nm 29-39 (Song).
- PEALD AlN ~1.7 W/mK (membrane; ASS 2015). Thermal ALD claims suspect.
- TBC: AlN/Si 95-105 (Nieminen 2024) or 170-280 MW/m2K (Perez); AlN/SiO2 60-300 (Vaziri). Cu/AlN: NOT FOUND. Cu/SiO2 ~30-90.
- Sidewall interface Al-SiO2 measured 2x planar (Park/Goodson ACS AMI 2017) -- only sidewall measurement found.
- Proxies for k: XRD rocking FWHM (~1/FWHM), grain size, O < 5%, H.
- Services: Measurlabs TDTR EUR 771-1436/sample; Laser Thermal FDTR; UCSD: Kummel (AlN, with Goodson TDTR), Renkun Chen (3w).
