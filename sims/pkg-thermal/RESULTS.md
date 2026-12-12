# Side-by-side (2.5D) logic + memory thermal study — 2026-10-30
Code: pkgtherm.py (3D FV solver, PETSc CG+BoomerAMG), cowos.py (GPU+HBM on interposer, lid, cold plate),
mcm.py (SoC + on-package LPDDR), study.py (experiments). Results: results/*.jsonl, results/88/*.jsonl.
Grid check: 0.25 mm -> 0.125 mm lateral, 60 -> 30 um z: <0.1 K change.

Scenarios (full package): h100 = 700 W GPU, 6x HBM 8-Hi 12 W; hbm4 = 1000 W, 6x 16-Hi 30 W; b200die = 600 W, 4x 12-Hi 18 W.
Cooling: liquid cold plate h=20 kW/m2K @35 C on TIM2 over a 55 mm Cu lid.

Baseline: h100 GPU 85 / DRAM 64 C; hbm4 GPU 107 / DRAM 89 C (over 85 C refresh trip).
Where the DRAM rise comes from (superposition): h100 23 K from GPU via lid/cold plate, 8 K own;
hbm4 33 K from GPU, 29 K own (of which ~30 K is across the 16 bond layers at the PHY edge).
Negligible (<0.5 K): ubump/underfill kz, interposer RDL, C4, base BEOL, die-height mismatch <=50 um, TIM over mold.
Small-moderate: interposer Si->glass/organic +4.5 K (hbm4), mold k 0.8->5 -1.9 K (hbm4), gap 0.6->3 mm -6.5 K.
Big: cold plate h, GPU power (+~3 K DRAM per 100 W GPU), HBM bond-layer kz, TIM1 (GPU), lid k.
LPDDR on-package (mcm): memory sits at plate temperature; 90% of its rise is SoC heat via the spreader; DAF/pad/gapfill irrelevant; AlN gapfill slightly worse.

AlN options in HBM stack (DRAM max C) h100 / b200die / hbm4:
 NCF 66.3/71.3/98.7 | MUF 64.4/68.6/93.2 | MUF+AlN filler(k_eff 3) 62.9/66.2/88.7 |
 HB SiCN 61.1/63.4/83.1 | HB AlN dielectric 60.5/62.5/81.2 | HB AlN + AlN-enhanced core BEOL (kz 5) 58.6/59.2/74.5 | ideal 57.7/57.6/71.1
PHY power share is the big unknown (hbm4 MUF: 79 -> 107 C across 0.2/0.5 .. 0.5/0.8 base/phy fractions).

# Inside-the-stack study (micro cells) — 2026-10-30
Code: micro.py (beol_cell = explicit Manhattan BEOL 2x2 um, tsv_cell = one TSV-pitch die period of a
face-to-back hybrid-bonded stack, stack_slab = x-z slab for videos), micro_study.py (A, B sweeps),
col_extra.py (thermal-TSV + via column case), pkg_micro.py (package cases with micro-derived layers),
video_micro.py / video_pkg.py. Interface TBRs explicit (pkgtherm tbr), lit digest in lit/LIT.md.

BEOL kz (W/mK, f_via 0.02): low-k 1.9 | SiO2/SiCN 3.75 (lit 3.4) | AlN5 9.9 | AlN15 ILD + SiCN caps 11.4 |
AlN15 ILD+caps 18.0 | AlN60 35.8. Interfaces cost 35% in SiO2. AlN15 kz vs Cu/AlN TBC 10 MW..1 GW: 10.4..25.6.
Die-period R'' (K mm2/W, pitch 40, Si 25 um): SiO2 everywhere 1.73 = BEOL 0.69 + Si 0.24 + bsp 0.28 + bond 0.29.
 AlN liner only 1.72 (-0.8%); AlN BEOL only 1.06; AlN bsp+bond 1.05; all AlN 0.44 (-75%).
 Liner: -2.3% at pitch 20, -0.2% at 80; ideal wrap (5 decades of G) -4%. microbump stacks: liner -0.6%.
 Thermal-TSV design (stacked-via column kz 200 over each TSV): liner matters more (pitch 40: SiO2 1.36,
 AlN 1.27, ideal 1.05; pitch 10: 0.175 / 0.162 / 0.106) but AlN liners reach only G_wrap 3e7..2e8
 W/m2K (interface-limited) and capture <1/3 of the ideal gain. Better: AlN in the bond/bsp dielectrics.
Package (hbm4 1000 W GPU + 16-Hi 30 W, DRAM max C): ubump MUF lit-like (no dummy bumps, ~10 K mm2/W
 per layer) 92.9 | with dense dummy bumps 83.4 | +AlN liner 83.3 | MUF+AlN filler 82.2 |
 HB SiO2 78.3 | HB AlN liner only 78.3 | AlN BEOL only 76.3 | AlN bsp+bond only 75.6 | HB all AlN 72.9
 (film k 5: 74.3, k 60: 72.1). GPU 107.3 in all.
 hbm4e20 (1200 W, 20-Hi 40 W): HB SiO2 90.2 -> all AlN 82.1 (k5 84.2, k60 80.9): AlN brings it under 85 C.
Verdict: TSV liners are not the gap. The gap is the dielectrics the vertical heat crosses (BEOL ILD+caps,
backside passivation, bond dielectric). Key unknowns: AlN film k at 0.1-1 um, Cu(barrier)/AlN TBC.
