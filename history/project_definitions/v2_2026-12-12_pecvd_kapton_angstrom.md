# Final project: in-plane thermal conductivity of PECVD films vs. thickness, with an IR camera

Draft 2, 2026-12-12. It replaces the 2026-12-02 spin-coated draft (kept as `PROJECT_DEFINITION_2026-12-02_spincoat.md`).
What changed:
- A partner lab now makes the samples by PECVD, so we no longer spin-coat filled epoxy.
- Phase 1 varies **thickness** of one material. Varying composition moves to phase 2.

## 1. Question

How does the in-plane thermal conductivity of a PECVD dielectric film depend on its thickness, from about
0.25 to 2 µm? We answer it by imaging the temperature along heated strips with a thermal camera.

Why it matters:
- In a chip stack, the thin dielectric films are the thermal bottleneck. They make up 86 % of a die
  period's resistance in our HBM model (`sims/pkg-thermal/RESULTS.md`).
- At these thicknesses, a film's k is usually well below the bulk value. Small grains, a poor-quality
  first layer (the "nucleation layer") and interfaces all lower it.
- How much k drops at 0.1–1 µm was the main unknown in our research proposals (`proposals/`).
- A thickness series separates the film's own k from a degraded layer at its base. That's why thickness
  is the better first variable than composition.

## 2. Samples

**Substrate: thin Kapton strips, not silicon.**
- A sub-µm film on a Si wafer is invisible to an in-plane measurement. The wafer carries about 10⁴× more
  sideways heat than the film does.
- We deposit instead on 7.5 µm Kapton HN, a polyimide film that survives PECVD temperatures up to about
  350 °C.
- Kapton is a poor conductor: k·t ≈ 0.9 × 10⁻⁶ W/K. A 1 µm film carries a comparable or larger share of
  the heat (table below).
- Pieces are cut into about 5 × 20 mm strips after deposition (about 10 mm free span).

**Film material: AlN, made with the partner lab's standard PECVD recipe.** We don't tune the recipe;
only the deposition time changes, to set the thickness. PECVD AlN is usually amorphous or fine-grained,
so we expect k well below bulk (bulk AlN is about 285 W/m·K). We plan for 3–10 W/m·K.

**Holding the strip flat (added 2026-12-12):**
- A 7.5 µm Kapton strip held at one end won't stay flat. Its own weight makes it droop more than its own
  length, and stress in the AlN film (from the CTE mismatch after deposition) rolls it into a curl.
- Fixes, all adopted:
  1. **A taut bridge:** the strip is clamped at both ends, the heater clamp at one end and a cold clamp at the
     other, and pulled lightly taut by a spring.
  2. **A short span:** strips about 5 × 20 mm, with about 10 mm free between the clamps. The heat fades out
     within 2 mm, so this is enough. The fit includes the cold clamp as a boundary.
  3. **AlN on both sides:** the same thickness on each side, so the stress balances. This also doubles the
     signal; it takes two runs per sample.
  4. ~~12.5 µm Kapton as a fallback~~: dropped 2026-12-12. A bilayer-curvature estimate shows one-sided AlN curls 12.5 µm Kapton to about 2.2 mm radius vs 1.3 mm on 7.5 µm, so thicker Kapton barely helps; coating both sides is the fix (see calc/principles.py).
- **Step 1, before the full order:** a test piece of 1 µm AlN on 7.5 µm Kapton, one coated on one side and one
  on both sides. Check that it lies flat and doesn't crack.

**Thickness series:**
- Thicknesses, per side: 0 (bare Kapton, coated the same way), 0.25, 0.5, 1 and 2 µm.
- 3 strips per thickness, so 15 strips in all.
- Each run also coats a **Si witness piece**. Its film thickness is measured by ellipsometry or with a
  profilometer step. We also weigh the Kapton before and after deposition.

**References of known k, same size:** bare Kapton (about 0.12 W/m·K, datasheet) and 25 µm stainless steel
foil (about 15 W/m·K).

**Expected signal, AlN on one side** (two-sided: 0.25 → 62–85 %, 0.5 → 77–92 %, 1 → 87–96 %, 2 µm → 93–98 %; vacuum, radiative loss only, ε ≈ 0.9, h ≈ 5.5 W/m²K per side; AlN k = 3 or 10 W/m·K):

| AlN t (µm) | AlN share of the sideways heat (k = 3 / 10) | Decay length 1/m, mm (k = 3 / 10) |
|---|---|---|
| 0 (bare)  | 0 %          | 0.29 |
| 0.25      | 45 / 73 %    | 0.39 / 0.56 |
| 0.5       | 62 / 85 %    | 0.47 / 0.73 |
| 1         | 77 / 92 %    | 0.60 / 1.00 |
| 2         | 87 / 96 %    | 0.79 / 1.38 |

## 3. Method

**Analysis: a thickness series.**
- Each strip gives its total sideways conductance per unit width, G = Σ k·t = k_Kapton·t_K + k_film·t_f.
- Plot G against film thickness t_f.
- The **slope is k_film** (in-plane).
- The intercept is the bare substrate plus its coating. It's measured directly on the 0 µm strips, so the
  Kapton and black coat cancel out instead of needing to be known.
- If the line bends at small t_f, or extends to cross zero film contribution at some t₀ > 0, the film has a
  low-k layer about t₀ thick at its base.

**A. Ångström method (main).**
1. Clamp one strip end in a small copper clamp screwed onto a power resistor (10–47 Ω, 2–5 W), and the other
   in a cold clamp on a light spring, leaving about 10 mm free.
2. An Arduino switches the resistor on and off every 10–20 s (0.05–0.1 Hz; faster drive dies within 0.2 mm on bare Kapton) through a MOSFET from a 5–12 V supply. A square
   wave is fine: the analysis uses its main frequency. Set the power so the clamp swings only a few °C.
   A soldering iron was ruled out: it can't be switched quickly, and it runs far too hot.
3. A thermocouple glued to the clamp, read by an amplifier board on the Arduino, logs the heater temperature
   and serves as the reference for the camera check.
4. The IR camera records raw frames for 10+ cycles.
5. At two points a distance L apart, read the amplitude ratio and phase lag. Then
   α_eff = L² ω / (2 ln(A₁/A₂) Δφ).
6. Convert to conductance: G = α_eff · Σ(ρ c_p t). Kapton dominates this heat-capacity sum, and its value is
   in the datasheet. The film's part comes from its measured thickness and literature ρ·c_p.
7. Surface losses cancel to first order in this formula, so the heat-transfer coefficient h isn't needed.

**B. Steady-state fin (cross-check).**
- At constant heater power, fit T(x) − T∞ ∝ cosh(m(L_f − x)), with m² = 2h / G.
- h comes from the 0 µm strips and the steel foil. Then G for each film strip follows.

**Losses:** run in a small rough-vacuum box with an IR window (ZnSe or Ge; thin LDPE as the cheap option).
Radiation is then the only loss, and it's the same for every strip because every strip has the same coat.

## 4. Camera improvements (the part we build)

**Resolution sets the limit.** The decay lengths are 0.3–1.4 mm (table above), shorter than in the
spin-coated plan because these strips are about 10× thinner. For ≥15 pixels per decay length on the bare
and thinnest strips, we need about **0.02–0.03 mm per pixel**.

1. **Optics:** a close-up IR lens, about 25 µm/pixel class, on a rigid mount at a fixed working distance.
   This is now the single most important purchase.
2. **Spatial calibration:**
   - image a heated wire or a hot grid of known spacing
   - measure the point-spread function (PSF) with a knife edge
   - deconvolve the profiles with it
3. **Emissivity:**
   - thin films and 7.5 µm Kapton are partly transparent in the camera's 8–14 µm band
   - every strip, including the 0 µm ones, gets the same thin matte-black coat on the imaged side (ε ≈ 0.95)
   - because every strip has it, the coat's own conductance falls into the intercept and cancels
   - check by ASTM E1933
4. **Temperature calibration:**
   - fix the emissivity and turn auto-ranging off
   - check against a thermocouple at 3 temperatures
   - use radiometric (raw) export only
5. **Noise:** frame averaging, plus lock-in demodulation at the drive frequency for method A.
6. **Super-resolution (stretch):** sub-pixel shifted frames on a micro-stage.
7. **Software:** a Python script that:
   - reads the raw frames
   - extracts the profile along each strip
   - demodulates amplitude and phase per pixel
   - fits α, G and then k_film from the thickness series
   - propagates the uncertainty, including the error in film thickness

## 5. Pass marks

- Kapton and the steel foil read within 15 % of their reference k, by both methods.
- Repeat strips at one thickness agree within 10 % in G.
- Methods A and B agree within 20 %.
- Resolution: at least 15 pixels per decay length on the bare Kapton strip.
- Film signal: on the 1 µm strip, the film's share of G must be bigger than the scatter between repeat strips.
- **Science result:** in-plane k_film with uncertainty, from the slope; whether k depends on thickness; and
  t₀, the thickness of any low-k layer at the film's base.

## 6. Phase 2 (if time allows): other films

At 1 µm and with the same method, compare AlN with PECVD SiO₂ (today's baseline) and SiNₓ, if the partner
lab can make them.

## 7. Risks and fallbacks

- **Film stress curls or cracks the Kapton:**
  - ask the partner what stress their standard recipe gives
  - deposit on both sides (this also doubles the signal)
  - cap thickness at 1 µm
- **The recipe runs hotter than about 350 °C, or Kapton isn't allowed in their tool:** use ready-made
  silicon nitride membrane windows (about 200 nm thick) instead. The method stays the same.
- **Not an option: bare or oxidized silicon wafers.** The silicon carries about 10⁴× more sideways heat
  than the film, and an oxide layer doesn't isolate the film from it.
- **Resolution too low:**
  - use thicker films, since 2 µm already gives 0.5–1.4 mm decay lengths
  - use a lower drive frequency
  - borrow a camera with a microscope lens
- **The coat dominates G:** make it as thin as possible, and confirm by weighing that it's the same on every strip.

## 8. Biggest unknowns, next moves

1. **The partner lab's standard AlN recipe:**
   - its deposition temperature, and whether Kapton is allowed in their chamber
   - its deposition rate, film stress and the thickest film they'll grow
   - whether they can coat both sides
   - turnaround and cost
2. **The camera:** we already have one. Its model, lenses, frame rate and raw-data export are still to be checked; that is not blocking.
3. **First test:** image a bare 7.5 µm Kapton strip with the stock lens. That measures today's mm/pixel and
   noise, and so sizes the close-up lens.

Not covered here:
- vertical (cross-plane) k — the deck's heat-flow rig can't resolve sub-µm films
- TDTR on sputtered AlN (the research proposals)
- film stress beyond the curl check above

## Physics checks (2026-12-12; numbers from calc/principles.py, shown on the review page)
- Heater mount: in vacuum, the heater sits on an aluminum post (3×3×12 mm, G ≈ 0.15 W/K) so it stays about 10 K above room temperature. An insulating post would creep about 77 K. 47 Ω at 12 V gives 3.1 W, and the clamp swings about 1.3 K at 0.1 Hz.
- Heat capacity: use the measured c_p for AlN (≈740 J/kg·K), not Dulong–Petit (1217). At 2 µm/side that error would inflate k by 29%.
- Through-thickness equilibration is about 0.3 ms, and the top-to-bottom ΔT is about 2 mK, so the 1-D model is valid.
- Averaging 900 frames (NETD 50 mK) gives 1.7 mK noise, against a 50 mK signal at 3 L_d.
- Kinetic theory: grains of 1–2 nm give k ≈ 6–11 W/m·K, consistent with the planned 3–10 range. This is the hypothesis behind the thickness series.
- Deposition temperature assumed 300 °C for the stress estimate; ask the partner lab.
