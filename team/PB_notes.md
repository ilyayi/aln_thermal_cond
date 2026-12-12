# PB meeting notes and the plan they led to

These are the notes from our meeting with PB (our advisor). Plain bullets are the original notes. Lines starting with **Update:** were added later and match the current plan (Dec 12, 2026). The full plan, the physics and every calculation are in the [main README](../README.md).

## 1. The plan in short

- **Goal:** measure the in-plane thermal conductivity of thin films with our own IR camera. We compare a 1 µm SiO<sub>2</sub> film with a 1 µm AlN film to show that AlN is better, and we measure AlN at 0.5, 1, 2 and 4 µm to see how $k$ changes with thickness.
- **Samples:** we deposit the films ourselves in the Nano3 clean room, on one side of a thin substrate. The substrate is still open: 7.5 µm polyimide is the lead option, pending PB and Nano3. We cut 5 × 20 mm strips (10 mm free span, 3 per type) plus bare substrate strips.
- **Witness piece:** an oxidized Si piece goes into every run, for film thickness (profilometer or ellipsometer), roughness and grain size (AFM), and optionally cross-plane 3ω.
- **Measurement:** we heat one end of the strip in vacuum (below 0.3 Pa) and film the steady temperature along it. The temperature falls off as $e^{-x/L_d}$. A bare strip in the same frame gives the substrate's part, and
  $k_\text{film} = h_\text{tot}(L_d^2 - L_\text{sub}^2)/t_\text{film}$.
- **Black coat on one face:** the coat goes on the film face, which looks at the camera. The back is bare substrate on every strip, and we measure its emissivity with the camera against a thermocouple. All strips share the coat, the heater and the frame, so the radiative loss $h_\text{tot}$ cancels when we compare films.
- **Heater:** a 47 Ω resistor in a Cu clamp on a small Al post, switched by an Arduino and a MOSFET (PWM sets the power, about 1.5 W for a 10 K rise).
- **Dropped since the first version:** the soldering iron, the steel reference strip, the lock-in (Ångström) method as the main analysis, the slope-of-conductance method, and the black coat on both faces.

## 2. Why not SiO<sub>2</sub> on glass or Si for the camera measurement

On a thick substrate the substrate carries almost all of the sideways heat, and the film becomes invisible to an in-plane camera measurement. Here is the share of the sideways heat carried by 1 µm of AlN (k ≈ 6 W/m·K):

- 7.5 µm polyimide: about 87%
- 1 mm glass slide: about 0.4%
- 525 µm Si wafer: about 0.01%

So oxidized Si is useful as the witness piece, but not for the camera. The SiO<sub>2</sub> film is measured on the same thin substrate as the AlN, where it carries about 59% of the heat.

## 3. Meeting notes with updates

- Soldering iron held vertical with a stand.
  - **Update:** replaced by the resistor heater on an aluminum post. It gives steady, repeatable power that the Arduino can switch on and off.
- CVD/PVD needed, can be done in Nano3 clean room.
  - **Update:** we deposit both films (SiO<sub>2</sub> and AlN) ourselves in Nano3. Still to confirm: which tools, the substrate temperature, the film stress, and whether our substrate is allowed in the chamber. One-sided films may curl, so a test deposition comes first.
- Cross plane difficult but in plane can just use IR camera.
  - **Update:** agreed. In-plane is the main measurement. Cross-plane can be added with 3ω on the Si witness pieces if PB's lab has the setup.
- Look at the voltage (indirect measurement), voltage proportional to temperature; use 3 omega to measure voltage because of thermal power (I²R) cos(ωt).
  - **Update:** a small correction. With a current I₀cos(ωt), the power is I₀²R(1 + cos 2ωt)/2, so the heating and the resistance oscillate at 2ω and the voltage picks up a small 3ω part that a lock-in amplifier reads. 3ω needs a patterned metal line on top of the film (about 10 to 30 µm wide and 1 to 2 mm long, made by lithography, evaporation and lift-off), and it works best on oxidized Si.
- Issue with resolution (5 to 10 microns usually for typical IR cameras).
  - **Update:** 8 to 14 µm is the camera's wavelength band, which limits resolution to about 10 µm. With the stock lens, one pixel covers about 0.5 to 1 mm at normal distance. The bare strip's decay length is only 0.28 mm, so we need about 20 µm per pixel and a close-up lens. First step: find the camera model and check whether it exports raw temperature data.
- Interface resistance matters for cross-plane; 1 micron film is huge but very conductive.
  - **Update:** thin-film AlN is far below bulk. Bulk is about 285 W/m·K, and films are about 3 to 100 W/m·K depending on grain size. The thickness series shows how $k$ grows as the film gets thicker. Interface resistance mostly matters for cross-plane (3ω).
- BN is very expensive, likely unobtainable (about 6 month lead time).
  - **Update:** we stay with AlN, and SiO<sub>2</sub> is the comparison.
- Layer flatness important; AFM on surface flatness of AlN film; how much do interfaces matter?
  - **Update:** AFM gives roughness and grain size, not thickness or curl. Thickness comes from the witness piece (profilometer or ellipsometer). Strip curl is checked by eye and photo after the test deposition.
- Talk to Ram about a higher-res IR camera; alternative to electrical measurements; high-res heatmaps; lock-in amplifiers.
  - **Update:** still worth asking. A better camera or a close-up lens directly improves our measurement.
- Plot T vs x and derive an in-plane coefficient; compare with industry heatmaps; averaging techniques.
  - **Update:** yes, this is exactly the analysis. We plot ln T vs x and fit its slope ($-1/L_d$). Averaging many heater-on and heater-off images is how we beat the camera noise (0.05 K per frame becomes about 0.3 mK).

## 4. Open questions for PB and Nano3

- Which substrate should we use, and can it go into the Nano3 deposition tools?
- Which Nano3 tools deposit AlN and SiO<sub>2</sub>, at what substrate temperature and with how much film stress?
- Is there a vacuum chamber with an IR window (ZnSe or Ge) and a rotary-vane pump we can borrow? A diaphragm pump is not enough, since we need below 0.3 Pa.
- Can Ram's camera (or ours with a close-up lens) reach about 20 µm per pixel?
- Does PB's lab have a 3ω setup or a lock-in amplifier, and can we get lithography time for the metal lines? (optional)

## 5. Timeline

The task list and Gantt chart are in [NANO120A_plan.xlsx](NANO120A_plan.xlsx), built by [build_gantt.py](build_gantt.py). Key dates:

- **Feb 5:** bare substrate strips repeat within 3%.
- **Feb 10:** go/no-go on one-sided films after the test deposition.
- **Feb 26:** all films characterized (thickness, roughness, curl).
- **Mar 8:** all measurements done.
- **Mar 12:** $k$ reported with error bars for every strip type.

Owners follow the team's original sheet: Osama on materials, Max on the camera, Rohan on the setup, and Ilya and Osama on deposition. The newer tasks (analysis code to Ilya, camera calibration and $\varepsilon_\text{back}$ to Max, optional 3ω to Rohan) are suggested owners for the team to confirm.
