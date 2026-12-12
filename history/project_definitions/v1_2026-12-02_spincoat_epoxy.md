# Final project: in-plane thermal conductivity of spin-coated AlN / h-BN films with an IR camera

Draft, 2026-12-02. It builds on the design-pathway deck (`presentation/`): same films, same lab, new measurement.

## 1. Question

Do spin-coated AlN- and h-BN-filled epoxy films spread heat sideways (in-plane) better than the
SiO₂-type baseline? We answer it by imaging the temperature along a heated film strip with a thermal
camera and fitting the profile for k_in-plane.

Why in-plane: in a chip stack, lateral spreading moves heat away from hot spots (the PHY edge in our HBM
model) toward the cooler parts of the die. Spin coating lays h-BN platelets flat, which should *raise*
in-plane k while lowering vertical k. Measuring in-plane k turns that risk from the deck into a result.

## 2. Samples (from the deck, unchanged)

- Recipes: neat epoxy; AlN 20 and 40 vol %; h-BN 20 and 40 vol %; SiO₂ powder 40 vol % (baseline).
- Spin-coated at MRSEC, then cured. For this test, films are made **free-standing** (peeled from a release
  liner, e.g. Kapton or PTFE sheet). Strips are about 5 × 40 mm, 50–100 µm thick, and 3 per recipe.
- Why free-standing: on a substrate, the substrate carries most of the sideways heat and hides the film.
- References of known k, cut to the same strip size: Kapton (about 0.12 W/m·K, datasheet), plus one
  higher-k strip such as a 25–50 µm stainless steel foil (about 15 W/m·K). These calibrate the whole method.

## 3. Method

**A. Ångström method (main).**
1. Clamp one end of the strip to a small heater block (a resistor or a Peltier).
2. Drive the heater with a sine wave of about 0.02–0.1 Hz, from an Arduino and a MOSFET.
3. The IR camera records the strip for 10+ periods.
4. At two points, a distance L apart, read the amplitude ratio A₁/A₂ and the phase lag Δt. Then
   α = L² / (2 Δt ln(A₁/A₂)), and k = α ρ c_p. ρ comes from mass and volume; c_p from DSC at MRSEC or a rule of mixtures.
5. To first order, surface losses cancel in this formula, so we don't need to know the heat-transfer coefficient h.

**B. Steady-state fin (cross-check).**
1. Hold the heater at a constant power.
2. Fit the profile T(x) − T∞ ∝ cosh(m(Lf − x)), with m² = 2h / (k t).
3. Calibrate h with the reference strips.
4. A gross disagreement with method A flags a bad emissivity, poor contact or a leak along the strip.

**Losses.** Run in a small box under rough vacuum, or at least draft-shielded, so convection does not set
the profile. The camera looks through an IR-transparent window: thin LDPE film is cheap, ZnSe or Ge is better.

## 4. Camera improvements (the part we build)

The resolution sets the limit. A free-standing 50 µm film with h ≈ 10 W/m²K has a decay length
1/m = √(k t / 2h) of about 0.7 mm at k = 0.2 and about 2 mm at k = 2 W/m·K. We want ≥ 15 pixels per decay
length, so **≤ 0.05–0.1 mm per pixel**. A stock handheld IR camera at its closest focus gives roughly
0.5–1 mm per pixel, so it can't resolve the low-k films as-is.

1. **Optics:** a close-up/macro IR lens for the camera, or a germanium macro lens on an adapter. The goal is
   ≤ 0.1 mm/pixel at a fixed working distance on a rigid mount.
2. **Spatial calibration:** image a heated wire or a printed hot grid of known spacing. Measure the
   point-spread function with a knife-edge, and deconvolve the profiles with it.
3. **Emissivity:** a thin, uniform matte-black or graphite coat on the strips and references
   (ε ≈ 0.95). Measure its added thickness and mass, and correct for them.
4. **Temperature calibration:** fix the emissivity and turn off auto-ranging. Run a two-point check
   against thermocouples on a reference block. Use radiometric (raw) export, not palette screenshots.
5. **Noise:** frame averaging, plus lock-in demodulation at the drive frequency for method A. Noise falls as
   √(number of frames), which lets small amplitudes far down the strip be used.
6. **Super-resolution (stretch):** sub-pixel shifted frames on a micro-stage, combined into one image.
7. **Software:** a Python script that reads the radiometric frames, extracts the profile along the strip,
   demodulates (amplitude and phase per pixel), fits α and k, and propagates the uncertainty.

## 5. Pass marks

- Kapton and the steel foil read within 15 % of their reference k, by both methods.
- Repeat strips of one recipe agree within 10 %.
- Methods A and B agree within 20 % on every film.
- Resolution: at least 15 pixels per decay length on the lowest-k film (neat epoxy).
- Science result: in-plane k of each recipe, with uncertainty. For h-BN, the in-plane/vertical anisotropy
  ratio, if the deck's vertical rig is also run.

## 6. Biggest unknown, next move

- **Unknown:** which thermal camera we have: its model, lenses, frame rate, raw-data access. This sets how
  much of §4 must be bought or built. The film recipes and spin coating are already planned in the deck.
- **Next move:** confirm the camera, then image the Kapton reference strip with the stock lens to measure
  today's mm/pixel and noise. That one test sizes the lens and averaging we need.

Not covered here: vertical (cross-plane) k (that's the deck's heat-flow rig), TDTR on sputtered AlN (that's the
research proposals in `proposals/`), and stress.
