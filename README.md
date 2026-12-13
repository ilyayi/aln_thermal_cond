# aln_thermal_cond

**In-plane thermal conductivity of thin AlN and SiO<sub>2</sub> films, measured with our own IR camera.**
UCSD NANO 119 capstone design, built and run in NANO 120A/B (Winter/Spring 2027).
Team: Osama, Max, Rohan, Ilya. Advisor: PB.

## Main idea

- **Question:** does a thin AlN film spread heat better than a thin SiO<sub>2</sub> film, and how does AlN's thermal conductivity change with thickness (0.5, 1, 2 and 4 µm)?
- **Why it matters:** in stacked chips like HBM memory, thin SiO<sub>2</sub>-type films trap most of the heat (86% of each die layer's heat resistance in our models). AlN could replace them, but its conductivity as a thin film is the big unknown.
- **How:** we deposit the films on one side of a thin substrate and cut 5 × 20 mm strips. Then we heat one end of each strip in vacuum and film it with an IR camera. How far the heat spreads along the strip (the decay length $L_d$) gives the film's conductivity $k_\text{film}$.
- **The trick:** a bare substrate strip sits next to every film strip in the same camera frame. Subtracting it removes the substrate's part, and the heat loss cancels when we compare films, so we don't need to know it exactly.

![Measurement rig](figures/fig1_setup.png)

## Progress (Dec 12, 2026)

The design is finished (NANO 119). Nothing has been built or measured yet. That starts in NANO 120A on Jan 4, 2027.

- [x] Project defined: SiO<sub>2</sub> vs AlN, plus the AlN thickness series
- [x] Method chosen: steady-state decay length per strip, a bare strip in every frame, black coat on the film face only ([section 7](#7-how-we-get-k-the-model))
- [x] Rig designed and parts listed ([section 5](#5-rig-and-parts))
- [x] All planning calculations: heat loss, decay lengths, pixel size, vacuum level, heater power, camera noise, error budget, film stress ([section 8](#8-calculations), [`model/calc.py`](model/calc.py))
- [x] Analysis code written and tested on simulated data ([`model/analysis.py`](model/analysis.py))
- [x] Expected camera images and an expected result ([section 9](#9-expected-results))
- [x] Plan and Gantt chart for NANO 120A ([`team/`](team))
- [x] Meeting with PB; notes with updates in [`team/PB_notes.md`](team/PB_notes.md)
- [x] Earlier package thermal models that show why AlN films matter ([section 11](#11-earlier-thermal-models-why-aln-films-matter), [`sims/pkg-thermal`](sims/pkg-thermal))

## To do

**January: get ready**
- [ ] Pick the substrate and check that it's allowed in the Nano3 tools (PB, Nano3)
- [ ] Get materials, a vacuum chamber with an IR window and a rotary-vane pump, and a close-up IR lens (Osama, Jan 4 to 15)
- [ ] Find the IR camera model and check that it exports raw temperature data (Max, Jan 4 to 15)
- [ ] Build the rig (Rohan, Jan 4 to 22)
- [ ] Nano3 training; confirm the SiO<sub>2</sub> and AlN tools, deposition temperature and film stress (Ilya, Osama, by Feb 5)
- [ ] Calibrate the camera, measure the back-face emissivity, check that the vacuum gets below 0.3 Pa (Max, Jan 18 to 29)
- [ ] Agree on the success metric and the task owners (whole team)

**February to March: make and measure**
- [ ] Measure bare substrate strips. Milestone 1: they repeat within 3% (Max, Feb 5)
- [ ] Test deposition of 1 µm AlN on one side and check curl. Milestone 2: go/no-go (Ilya, Osama, Feb 8 to 10)
- [ ] Deposit 1 µm SiO<sub>2</sub> and 0.5, 1, 2 and 4 µm AlN, 3 strips each, with a Si witness piece in every run (Ilya, Osama, Feb 11 to 24)
- [ ] Measure film thickness, roughness and grain size, and check curl. Milestone 3 (Rohan, Feb 26)
- [ ] IR measurements of every strip. Milestone 4 (Max, Mar 8)
- [ ] Analysis: $k$ for every strip with error bars, the AlN/SiO<sub>2</sub> ratio, and $k$ vs thickness. Milestone 5 (Ilya, Mar 12)
- [ ] Presentation and NANO 120B plan (whole team, Mar 15)
- [ ] Optional: cross-plane 3ω on the witness pieces, if PB's lab has the setup (Rohan)

> All numbers in this README are **planning numbers** from [`model/params.py`](model/params.py). No film has been measured yet. Every number comes from [`model/calc.py`](model/calc.py), and every figure comes from [`model/figures.py`](model/figures.py).

---

## Contents

1. [Project description](#1-project-description)
2. [Decisions and open questions](#2-decisions-and-open-questions)
3. [Diagrams: pipeline and timeline](#3-diagrams)
4. [Samples](#4-samples)
5. [Rig and parts](#5-rig-and-parts)
6. [Measurement protocol](#6-measurement-protocol)
7. [How we get k: the model](#7-how-we-get-k-the-model)
8. [Calculations 1 to 14](#8-calculations)
9. [Expected results](#9-expected-results)
10. [Risks and fallbacks](#10-risks-and-fallbacks)
11. [Earlier thermal models (why AlN films matter)](#11-earlier-thermal-models-why-aln-films-matter)
12. [Team](#12-team)
13. [Repo map and how to run](#13-repo-map-and-how-to-run)
14. [References](#14-references)

---

## 1. Project description

**Problem.** Chips stacked on top of each other, such as HBM memory, are limited by heat. Our earlier package models ([section 11](#11-earlier-thermal-models-why-aln-films-matter)) found that the thin SiO<sub>2</sub>-type dielectric films inside a stack account for about 86% of the heat resistance of each die layer. AlN is a candidate replacement, since bulk AlN conducts heat about 200 times better than SiO<sub>2</sub> (285 vs 1.4 W/m·K). Thin AlN films are much worse than bulk, though, and their conductivity depends on thickness and grain size. That film value is the main unknown.

**What we measure.** The in-plane thermal conductivity $k_\text{film}$ of SiO<sub>2</sub> and AlN films, using equipment a student team can get: an IR camera with a close-up lens, a small vacuum chamber, a resistor heater and an Arduino.

**Why a thin substrate.** For the camera to see the film, the film has to carry most of the sideways heat. On a 7.5 µm polymer substrate, 1 µm of AlN carries 87% of it. On a glass slide it would carry 0.4%, and on a silicon wafer 0.008% ([calc 14](#calc-14-why-not-a-silicon-wafer-or-a-glass-slide)). The substrate is not chosen yet; it waits on PB and Nano3. The numbers here assume 7.5 µm polyimide ($k$ = 0.12 W/m·K).

**The idea in one line.** Each strip is a cooling fin. Heat flows along the strip and leaks out of both faces by radiation, so the temperature falls off as $e^{-x/L_d}$ with

$$
L_d=\sqrt{\frac{G}{h_\text{tot}}}, \qquad G = k_\text{sub}t_\text{sub}+k_\text{film}t_\text{film}
$$

A bare substrate strip in the same camera frame gives the substrate's part of $G$, and the difference between the two strips gives $k_\text{film}$. Because every strip has the same black coat, sits on the same heater and is filmed in the same frame, the radiative loss $h_\text{tot}$ is the same for all of them. It cancels when we compare AlN to SiO<sub>2</sub> or one AlN thickness to another.

**Success metric (proposed; the team still has to agree on it).** Report $k_\text{film}$ for each strip type with a 1σ error under 15%. To pass:
- the bare strips repeat $L_\text{sub}$ within 3%;
- the 3 strips of each type agree within their error bars;
- the AlN/SiO<sub>2</sub> ratio is above 1 by at least 3σ.

---

## 2. Decisions and open questions

Progress and the to-do list are at the [top of this page](#progress-dec-12-2026).

### Decided

- **Films:** 1 µm SiO<sub>2</sub>, and AlN at 0.5, 1, 2 and 4 µm, deposited by us (Ilya, Osama) in the Nano3 clean room on **one side** of a thin substrate.
- **Witness piece:** an oxidized Si piece goes into every deposition run. It gives the film thickness, and it can be used for cross-plane 3ω if PB's lab has the setup.
- **Strips:** 5 × 20 mm, 10 mm free span, clamped taut between a heater clamp and a spring-loaded cold clamp.
- **Coat:** a thin black coat on the film face only, which faces the camera. The back is bare substrate on every strip, and its emissivity $\varepsilon_\text{back}$ is measured with the camera against a thermocouple.
- **Heater:** a 47 Ω resistor in a Cu clamp on a 3 × 3 × 12 mm Al post. An Arduino and a MOSFET switch it, and the PWM duty sets the power.
- **Method:** steady state, one decay length per strip, with a bare reference strip in every camera frame. The measurement runs in vacuum below 0.3 Pa, which needs a rotary-vane pump ([calc 8](#calc-8-air-vs-vacuum-and-how-good-the-vacuum-must-be)).
- **Dropped:**
  - the stainless-steel reference strip (not needed, since $h_\text{tot}$ cancels in every comparison);
  - the Ångström (lock-in) method and the slope-of-conductance-vs-thickness method as the main analysis;
  - the black coat on both faces;
  - spin-coated AlN- and h-BN-filled epoxy (the first idea).

### Open questions

| Question | Who decides | Why it matters |
|---|---|---|
| Which substrate (7.5 µm polyimide or something else)? Is it allowed in the Nano3 chamber? | PB, Nano3 | Sets $G_\text{sub}$, the strip curl and the deposition temperature limit |
| Which Nano3 tool deposits AlN and SiO<sub>2</sub>, at what temperature and stress? | Nano3 | Curl of one-sided strips ([calc 13](#calc-13-film-stress-and-curl-of-one-sided-strips)) |
| Camera model, raw temperature export, and a close-up lens that reaches ~20 µm/pixel | Max, Ram | The bare strip needs ≤ 18.5 µm/pixel ([calc 7](#calc-7-pixel-size-optics-and-field-of-view)) |
| A vacuum chamber with an IR window and a rotary-vane pump to borrow | PB | Air would shorten $L_d$ and add an unknown loss ([calc 8](#calc-8-air-vs-vacuum-and-how-good-the-vacuum-must-be)) |
| Is $\varepsilon_\text{back}$ the same on AlN and SiO<sub>2</sub> strips? | measured in Jan | The substrate is partly IR-transparent, so the film under it may show through |
| Does PB's lab have a 3ω setup? | PB | Optional cross-plane check on the witness pieces |

### Decision log

| Date | Decision | Where |
|---|---|---|
| 2026-10-30 | Package and stack thermal models: the SiO<sub>2</sub>-type films, not the TSV liner, are the bottleneck. AlN in all films cuts a die period's resistance by 75%. The unknown is AlN film $k$ at 0.1 to 1 µm. | [`sims/pkg-thermal`](sims/pkg-thermal), [`history/labobot`](history/labobot) |
| 2026-10-31 to 11-12 | Proposals narrowed to a films-only study (the Nov 12 version needed TDTR, which we do not have) | [`history/proposals`](history/proposals) |
| 2026-12-02 | Capstone v1: spin-coated AlN- and h-BN-filled epoxy films | [`history/project_definitions/v1…`](history/project_definitions) |
| 2026-12-12 | v2: partner-lab PECVD AlN on both sides of polyimide strips, thickness series, in-plane $k$ by the Ångström method with our IR camera, steel reference strip, $k$ from the slope of conductance vs thickness | [`history/project_definitions/v2…`](history/project_definitions) |
| 2026-12-12 | Films deposited by us in Nano3 on one side; oxidized Si witness piece in every run | [`history/project_page_draft3…`](history) |
| 2026-12-12 | Goal set: SiO<sub>2</sub> vs AlN, plus the AlN thickness series. Analysis is a steady-state decay length per strip. | this README |
| 2026-12-12 | Steel strip dropped; black coat on the film face only; $\varepsilon_\text{back}$ measured; $h_\text{tot}$ cancels in comparisons; substrate choice left open | this README |

---

## 3. Diagrams

### Pipeline

```mermaid
flowchart TD
  A["Nano3 deposition<br/>SiO2 1 µm, AlN 0.5/1/2/4 µm<br/>one side of the substrate"] --> W["Si witness piece<br/>thickness t_film<br/>AFM grains"]
  A --> S["Cut 5 x 20 mm strips<br/>black coat on the film face"]
  S --> R["Rig in vacuum below 0.3 Pa<br/>film strip + bare strip<br/>in one camera frame"]
  R --> H["Heater on/off pairs<br/>wait 2 min, average 300 frames each"]
  H --> M["Rise map = on minus off<br/>average across the strip width"]
  M --> F["Fit ln θ vs x<br/>L_d (film), L_sub (bare)"]
  E["ε_back: camera vs thermocouple"] --> HT["h_tot = 4σT³(ε_front + ε_back)"]
  F --> K["k_film = h_tot (L_d² − L_sub²) / t_film"]
  HT --> K
  W --> K
  K --> O["AlN vs SiO2 ratio (h_tot cancels)<br/>k vs AlN thickness"]
```

### Timeline

The editable version is [`team/NANO120A_plan.xlsx`](team/NANO120A_plan.xlsx), built by [`team/build_gantt.py`](team/build_gantt.py).

```mermaid
gantt
  title NANO 120A plan (Winter 2027)
  dateFormat YYYY-MM-DD
  axisFormat %b %d
  section Setup
  Finalize test plan (all)                         :2027-01-04, 2027-01-08
  Materials + vacuum + lens access (Osama)         :2027-01-04, 2027-01-15
  Camera model + raw export (Max)                  :2027-01-04, 2027-01-15
  Build rig (Rohan)                                :2027-01-04, 2027-01-22
  Camera calibration + eps_back + vacuum (Max)     :2027-01-18, 2027-01-29
  3ω setup with PB lab, optional (Rohan)           :2027-01-25, 2027-02-19
  section Deposition
  Nano3 training + tool questions (Ilya, Osama)    :2027-01-11, 2027-02-05
  Test deposition, curl check (Ilya, Osama)        :2027-02-08, 2027-02-10
  SiO2 + AlN series + witness pieces (Ilya, Osama) :2027-02-11, 2027-02-24
  section Measurement
  Bare substrate strips (Max)                      :2027-01-25, 2027-02-05
  Film characterization (Rohan)                    :2027-02-15, 2027-02-26
  In-plane IR measurements (Max)                   :2027-02-22, 2027-03-05
  3ω on witness pieces, optional (Rohan)           :2027-02-24, 2027-03-08
  section Analysis
  Analysis code on simulated data (Ilya)           :2027-01-11, 2027-01-29
  k for every strip + ratio + k vs t (Ilya)        :2027-02-26, 2027-03-12
  Presentation + 120B plan (all)                   :2027-03-01, 2027-03-15
  section Milestones
  MS1 bare strips repeat within 3%                 :milestone, 2027-02-05, 0d
  MS2 go/no-go on one-sided films                  :milestone, 2027-02-10, 0d
  MS3 films characterized                          :milestone, 2027-02-26, 0d
  MS4 all measurements done                        :milestone, 2027-03-08, 0d
  MS5 k reported with error bars                   :milestone, 2027-03-12, 0d
```

---

## 4. Samples

| Strip type | Film | Strips | Planning $k$ (W/m·K) | Planning $L_d$ (mm) | Role |
|---|---|---|---|---|---|
| Bare substrate | none | 3 (plus one in every frame) | – | 0.28 | Gives $L_\text{sub}$, the substrate's part |
| SiO<sub>2</sub> | 1 µm | 3 | 1.3 | 0.43 | Today's dielectric, the comparison |
| AlN | 0.5 µm | 3 | 4.5 | 0.52 | Thickness series |
| AlN | 1 µm | 3 | 6.0 | 0.77 | Thickness series, compared with SiO<sub>2</sub> |
| AlN | 2 µm | 3 | 7.5 | 1.17 | Thickness series |
| AlN | 4 µm | 3 | 9.0 | 1.78 | Thickness series |

That is 18 strips. Each deposition run also gets an **oxidized Si witness piece** for thickness (profilometer or ellipsometer), roughness and grain size (AFM), and optionally cross-plane 3ω.

The planning $k$ values rising with thickness are our hypothesis, not data. Published thin-film AlN is about 2.5 to 9 W/m·K in-plane below 300 nm and higher in thicker films (Vaziri 2025; Song 2022), and the planning range here is 3 to 10 W/m·K.

**Strip cross-section, from the camera side:** black coat ($\varepsilon_\text{front}$ ≈ 0.95), then the film (none on bare strips), then the substrate, whose back face is bare ($\varepsilon_\text{back}$ is measured).

---

## 5. Rig and parts

| Part | Spec | Why ([calc](#8-calculations)) |
|---|---|---|
| IR camera | Uncooled LWIR, 8 to 14 µm, ~640 × 480, NETD ~50 mK, raw temperature export | Room-temperature emission peaks at 9.7 µm (calc 7) |
| Close-up lens | ~20 µm/pixel, f/1 to f/1.5 | Bare strip needs ≤ 18.5 µm/pixel; blur 12 to 18 µm (calc 7) |
| Vacuum chamber | Below 0.3 Pa, with a **rotary-vane** rough pump | Gas conduction below 5% of radiation (calc 8) |
| IR window | ZnSe or Ge, or a thin plastic film as the cheap option | The camera looks in from outside |
| Heater | 47 Ω resistor in a Cu clamp on a 3 × 3 × 12 mm Al post, 12 V | 1.5 W gives a 10 K rise at 49% PWM duty (calc 10) |
| Driver | Arduino + logic-level MOSFET, PWM, logs on/off times | Same power every time; on/off image pairs |
| Thermocouple + amplifier | Type K on the heater clamp, and one for the emissivity check | Gives $\theta_0$; calibrates $\varepsilon_\text{back}$ |
| Cold clamp | Light spring keeps the strip taut; 10 mm free span | The span is 5.6 $L_d$ or more for every strip (calc 3) |
| Black coat | Thin high-emissivity paint on the film face | Known $\varepsilon_\text{front}$; makes the semi-transparent film readable |
| Strips | 5 × 20 mm, 5 mm in each clamp | Two strips fit side by side in one frame (calc 7) |

---

## 6. Measurement protocol

1. Mount one **film strip and one bare strip** side by side, coated face up, both in the heater clamp and the cold clamp.
2. Pump below 0.3 Pa. Check the pressure gauge before every run.
3. With the heater **off**, record 300 frames (33 s at 9 fps).
4. Switch the heater **on** at the planned PWM duty (49% for a 10 K rise), wait **2 minutes** for steady state (the clamp time constant is 15 s, calc 10), and record 300 frames.
5. Switch off, wait 2 minutes, record again. Repeat the on/off pair 3 times. Alternating pairs cancels slow camera drift.
6. **Rise map:** average of the on frames minus average of the off frames. This removes fixed-pattern noise and anything that does not change with the heater.
7. **Profile:** average across the middle of each strip's width, then build $\theta(x)$ from the clamp edge.
8. **Fit:** weighted straight line of $\ln\theta$ vs $x$, from 0.3 mm past the clamp edge (lens blur) down to 50 mK, which gives $L_d$ and $L_\text{sub}$.
9. **Emissivity check (once per strip type):** a thermocouple on a bare-back strip, read through the camera, gives $\varepsilon_\text{back}$ for SiO<sub>2</sub> and AlN strips.
10. **Thickness** $t_\text{film}$ comes from the witness piece of the same run.
11. Compute $k_\text{film}$ ([section 7](#7-how-we-get-k-the-model)) with [`model/analysis.py`](model/analysis.py).

---

## 7. How we get k: the model

**Variables**

| Symbol | Meaning | Units |
|---|---|---|
| $x$ | distance along the strip from the heater clamp edge | m |
| $\theta(x)$ | temperature rise above room temperature, $T(x)-T_\text{room}$ | K |
| $\theta_0$ | rise at the clamp edge (planned 10 K) | K |
| $k_\text{sub}, t_\text{sub}$ | substrate conductivity and thickness (0.12 W/m·K, 7.5 µm) | W/m·K, m |
| $k_\text{film}, t_\text{film}$ | film conductivity (what we want) and thickness (from the witness piece) | W/m·K, m |
| $G$ | sheet conductance, heat carried sideways per unit width per unit gradient | W/K |
| $\varepsilon_\text{front}, \varepsilon_\text{back}$ | emissivity of the coated face and the bare back face | – |
| $\sigma$ | Stefan-Boltzmann constant, 5.67 × 10<sup>−8</sup> | W/m²K⁴ |
| $T$ | strip temperature, ~300 K | K |
| $h_\text{tot}$ | total loss coefficient of both faces | W/m²K |
| $L_d$, $L_\text{sub}$ | decay length of a film strip and of the bare strip | m |
| $\ell$ | free span to the cold clamp (10 mm) | m |

**Radiative loss.** For a rise of ~10 K the radiation law can be linearized. Each face loses $h\,\theta$ per unit area with $h = 4\varepsilon\sigma T^3$, and the two faces add:

$$
h_\text{tot}=h_\text{front}+h_\text{back}=4\sigma T^3\left(\varepsilon_\text{front}+\varepsilon_\text{back}\right)
$$

**Fin equation.** Heat flows along the strip ($G$) and leaks out of both faces ($h_\text{tot}$). The strip is thin enough to be one temperature through its thickness ([calc 9](#calc-9-the-strip-is-one-temperature-through-its-thickness)). An energy balance on a slice $dx$ gives:

$$
G\,\frac{d^2\theta}{dx^2}=h_\text{tot}\,\theta,\qquad G=k_\text{sub}t_\text{sub}+k_\text{film}t_\text{film}
$$

**Solution.** The cold clamp holds $\theta(\ell)=0$, which gives:

$$
\theta(x)=\theta_0\,\frac{\sinh\!\big((\ell-x)/L_d\big)}{\sinh(\ell/L_d)}\;\approx\;\theta_0\,e^{-x/L_d},\qquad L_d=\sqrt{\frac{G}{h_\text{tot}}}
$$

The exponential is within 0.5% out to $3L_d$ for every strip ([calc 3](#calc-3-finite-span-cold-clamp-10-mm-away)).

**Decay length from the data.** Any two points give $L_d$, and $\theta_0$ cancels:

$$
L_d=\frac{x_2-x_1}{\ln(\theta_1/\theta_2)}
$$

The real analysis uses all the points: a weighted straight-line fit of $\ln\theta$ vs $x$, slope $-1/L_d$.

**Film conductivity.** From $L_d$ we get the strip's conductance, $G=h_\text{tot}L_d^2$. The bare strip in the same frame gives the substrate's part, $G_\text{sub}=h_\text{tot}L_\text{sub}^2$. The difference is the film:

$$
k_\text{film}=\frac{G-G_\text{sub}}{t_\text{film}}=\frac{h_\text{tot}\left(L_d^2-L_\text{sub}^2\right)}{t_\text{film}}
$$

**Comparisons do not need $h_\text{tot}$.** For two strips $a$ and $b$ (AlN vs SiO<sub>2</sub>, or two AlN thicknesses):

$$
\frac{k_a}{k_b}=\frac{\left(L_a^2-L_\text{sub}^2\right)/t_a}{\left(L_b^2-L_\text{sub}^2\right)/t_b}
$$

The same holds for anything shared by all strips: the black coat (its own small conductance is included in $L_\text{sub}$ and cancels), the heater power, and the pixel scale.

**Uncertainty.** With $D=L_d^2-L_\text{sub}^2$ and independent errors:

$$
\frac{\delta k}{k}=\sqrt{\left(\frac{2L_d^2}{D}\frac{\delta L_d}{L_d}\right)^2+\left(\frac{2L_\text{sub}^2}{D}\frac{\delta L_\text{sub}}{L_\text{sub}}\right)^2+\left(\frac{\delta t_\text{film}}{t_\text{film}}\right)^2+\left(\frac{\delta h_\text{tot}}{h_\text{tot}}\right)^2}
$$

For ratios the last term drops out.

---

## 8. Calculations

Run `python model/calc.py` to reproduce every number. Each calculation ends with the decision it drives.

### Calc 1. Radiative loss

$$
h_\text{face}=4\varepsilon\sigma T^3=4(0.95)(5.67\times10^{-8})(300)^3=5.82\ \text{W/m}^2\text{K}
$$

$$
h_\text{tot}=5.82+5.82=11.63\ \text{W/m}^2\text{K}
$$

If the bare back had $\varepsilon_\text{back}$ = 0.5 instead of 0.95, $h_\text{tot}$ would be 8.88 (−24%).
**Decision:** $\varepsilon_\text{back}$ matters for absolute $k$, so we measure it. It does not matter for ratios.

### Calc 2. Conductance, film share and decay length of every strip

$G_\text{sub}=k_\text{sub}t_\text{sub}=0.12\times7.5\times10^{-6}=9.0\times10^{-7}$ W/K, $\;G=G_\text{sub}+k_\text{film}t_\text{film}$, $\;L_d=\sqrt{G/h_\text{tot}}$, and the film share is $k_\text{film}t_\text{film}/G$.

| Strip | $k_\text{film}$ | $G$ (W/K) | Film share | $L_d$ (mm) |
|---|---|---|---|---|
| Bare substrate | – | 9.00 × 10<sup>−7</sup> | 0% | 0.278 |
| SiO<sub>2</sub> 1 µm | 1.3 | 2.20 × 10<sup>−6</sup> | 59% | 0.435 |
| AlN 0.5 µm | 4.5 | 3.15 × 10<sup>−6</sup> | 71% | 0.520 |
| AlN 1 µm | 6.0 | 6.90 × 10<sup>−6</sup> | 87% | 0.770 |
| AlN 2 µm | 7.5 | 1.59 × 10<sup>−5</sup> | 94% | 1.169 |
| AlN 4 µm | 9.0 | 3.69 × 10<sup>−5</sup> | 98% | 1.781 |

Range check: at $k$ = 3, the 0.5 µm strip gives 0.45 mm (62% film share) and the 4 µm strip gives 1.05 mm (93%). At $k$ = 10 they give 0.71 mm (85%) and 1.87 mm (98%). A 1 µm black coat with $k$ ≈ 0.3 adds 3 × 10<sup>−7</sup> W/K and moves $L_\text{sub}$ from 0.28 to 0.32 mm. It is on every strip, so it cancels.
**Decision:** every film strip is clearly longer than the bare one, so even the thinnest film is measurable. The substrate has to stay this thin.

### Calc 3. Finite span: cold clamp 10 mm away

The longest strip has $L_d$ = 1.78 mm, so $\ell/L_d$ = 5.6. At $x=3L_d$ the sinh profile is 0.53% below the pure exponential.
**Decision:** a 10 mm span is enough, and fitting a plain exponential up to $3L_d$ is fine. The fit code can also use the sinh form.

### Calc 4. Decay length from two points (1 µm AlN)

With $x_1$ = 0.5 mm, $\theta_1$ = 5.22 K, $x_2$ = 2.0 mm and $\theta_2$ = 0.744 K:

$$
L_d=\frac{2.0-0.5}{\ln(5.22/0.744)}=\frac{1.5\ \text{mm}}{1.948}=0.770\ \text{mm},\qquad \theta_0=\theta_1e^{x_1/L_d}=9.99\ \text{K}
$$

### Calc 5. Film conductivity from the decay lengths

$$
G=h_\text{tot}L_d^2=11.63\times(0.770\times10^{-3})^2=6.90\times10^{-6}\ \text{W/K}
$$

$$
G_\text{sub}=h_\text{tot}L_\text{sub}^2=11.63\times(0.28\times10^{-3})^2=9.12\times10^{-7}\ \text{W/K}
$$

$$
k_\text{AlN}=\frac{6.90\times10^{-6}-9.12\times10^{-7}}{1\times10^{-6}}=5.98\ \text{W/m·K}
$$

The SiO<sub>2</sub> strip ($L_d$ = 0.435 mm) gives $k_\text{SiO2}$ = 1.30 W/m·K. The ratio is **4.62**. If $h_\text{tot}$ were 0.75× or 1.3× our estimate, both $k$ values would scale by the same factor and the ratio would still be 4.62.
**Decision:** the AlN vs SiO<sub>2</sub> claim and the thickness trend do not depend on the emissivity numbers.

### Calc 6. Uncertainty budget (1σ)

Inputs: $\delta L_d/L_d$ = 3% (fit plus strip-to-strip scatter), $\delta t/t$ = 3% (witness piece), each $\varepsilon$ ± 0.03, which gives $\delta h_\text{tot}/h_\text{tot}$ = 2.2%.

| Strip | $k$ ± 1σ (W/m·K) | Relative | Without $h_\text{tot}$ (for ratios) |
|---|---|---|---|
| SiO<sub>2</sub> 1 µm | 1.3 ± 0.15 | 12% | 11% |
| AlN 0.5 µm | 4.5 ± 0.43 | 10% | 9% |
| AlN 1 µm | 6.0 ± 0.47 | 8% | 8% |
| AlN 2 µm | 7.5 ± 0.55 | 7% | 7% |
| AlN 4 µm | 9.0 ± 0.65 | 7% | 7% |

The AlN/SiO<sub>2</sub> ratio is 4.6 ± 0.6. The error is largest for short decay lengths, because $L_d^2-L_\text{sub}^2$ is then a small difference.
**Decision:** 3 strips per type and a 3% $L_d$ repeatability are enough for the 15% target. The thin SiO<sub>2</sub> strip is the hardest case.

### Calc 7. Pixel size, optics and field of view

Pixel needed: $\Delta x\le L_\text{sub}/15=0.278/15=18.5$ µm (our own rule: at least 15 pixels per decay length).
Wien peak: $\lambda_\text{max}=2898\ \mu\text{m·K}/300\ \text{K}=9.66$ µm, so we use an LWIR (8 to 14 µm) camera.
Blur: Airy radius $1.22\lambda N$ is 12 µm at f/1 and 18 µm at f/1.5 ($\lambda$ = 10 µm), which is about one pixel.
Field of view at 20 µm/pixel on 640 × 480: 12.8 × 9.6 mm. That fits two 5 mm strips side by side, and the longest strip needs $3L_d$ = 5.3 mm.
**Decision:** we need a close-up lens at about 20 µm/pixel, and we put a film strip and a bare strip in every frame.

### Calc 8. Air vs vacuum, and how good the vacuum must be

In air, natural convection adds about 8 W/m²K per face, so $h_\text{tot}$ = 27.6 W/m²K, $L_\text{sub}$ = 0.18 mm and the pixel would have to be ≤ 12 µm. The convection value is also uncertain, which would put an unknown into $h_\text{tot}$.
Residual gas at low pressure (free-molecular conduction, Corruccini; accommodation $\alpha$ = 0.8, air $\gamma$ = 1.4, $M$ = 0.029 kg/mol, gas constant $R$, pressure $p$):

$$
h_\text{gas}=\alpha\,\frac{\gamma+1}{\gamma-1}\sqrt{\frac{R}{8\pi MT}}\;p=0.94\ \text{W/m}^2\text{K per Pa, per face}
$$

To keep this below 5% of $h_\text{face}$ we need $p$ < 0.31 Pa (2 mTorr). A rotary-vane pump (~0.1 Pa) is fine, and a diaphragm pump (~100 Pa) is not.
**Decision:** measure in vacuum below 0.3 Pa with a rotary-vane pump ([figure 5](figures/fig5_losses_vs_pressure.png)).

### Calc 9. The strip is one temperature through its thickness

Biot number: $Bi=h_\text{face}t_\text{sub}/k_\text{sub}=3.6\times10^{-4}$. The top-to-bottom difference at a 10 K rise is $q\,t/k$ = 3.6 mK. The time for heat to cross the thickness, $d^2/4\alpha$, is 0.23 ms. The cut edges add only $t/w$ = 0.15% to the loss area.
**Decision:** the 1D fin model is valid, and the camera reading of the top face is the strip's temperature.

### Calc 10. Heater, power and timing

Full power: $P=V^2/R=12^2/47=3.06$ W. The Al post leaks $G_\text{post}=kA/L=200\times(3\times3\ \text{mm}^2)/12\ \text{mm}=0.150$ W/K. A 10 K rise needs $10\times0.150=1.50$ W, which is **49% PWM duty**. The most conductive strip takes only 1.0 mW of that, so the strips do not load the clamp.
Timing: the clamp plus resistor hold about 2.3 J/K, so $\tau=C/G_\text{post}$ = 15 s. The strip itself settles in $C''/h_\text{tot}$ = 1.8 s.
**Decision:** wait about 2 minutes (8 time constants) after each switch before recording.

### Calc 11. Camera noise and averaging

With 300 on frames and 300 off frames, averaged over 200 pixel rows across the strip:

$$
\sigma_\theta=\frac{\text{NETD}\sqrt2}{\sqrt{N_\text{frames}N_\text{rows}}}=\frac{0.05\sqrt2}{\sqrt{300\times200}}=0.29\ \text{mK}
$$

The signal at $3L_d$ is $10e^{-3}$ = 498 mK. This assumes the noise is independent between frames and pixels. The on/off subtraction removes fixed-pattern noise, and we stop the fit at 50 mK to stay well clear of whatever the real noise floor is.
**Decision:** noise is not the limit. Resolution, $\varepsilon$ and thickness are.

### Calc 12. Why thin-film AlN is far below bulk

Kinetic theory: $k=\tfrac13Cv\Lambda$. Here $C=\rho c_p$, $v$ = 6999 m/s is the averaged sound speed, and $\Lambda$ is the phonon mean free path. Bulk AlN (285 W/m·K) gives $\Lambda$ ≈ 51 nm. Grain boundaries cut it, $1/\Lambda=1/\Lambda_\text{bulk}+1/d_\text{grain}$:

| Grain size | $\Lambda$ | $k$ (W/m·K) |
|---|---|---|
| 1 nm | 1.0 nm | ~6 |
| 2 nm | 1.9 nm | ~11 |
| 5 nm | 4.6 nm | ~26 |
| 20 nm | 14.3 nm | ~81 |

This simple gray model is only a guide: it shows that grains of a few nm put $k$ in our 3 to 10 range. Grains often grow as a film gets thicker, which is our hypothesis for why $k$ should rise with thickness. AFM on the witness pieces checks it.

### Calc 13. Film stress and curl of one-sided strips

Thermal mismatch after cooling from a 300 °C deposition:

$$
\Delta\epsilon=(\alpha_\text{sub}-\alpha_\text{AlN})\,\Delta T=(20-4.5)\times10^{-6}\times273=4.23\times10^{-3}
$$

$$
\sigma_\text{film}=\frac{E_\text{AlN}}{1-\nu_\text{AlN}}\,\Delta\epsilon=1.11\ \text{GPa (compressive)}
$$

The Timoshenko bilayer formula then gives a curl radius of about 1.3, 1.3, 1.7 and 3.6 mm for 0.5, 1, 2 and 4 µm AlN on one side of 7.5 µm polyimide. That is tight enough to roll a 5 mm strip.
**Decision:** this is the biggest risk, so the test deposition comes first (Milestone 2). Fallbacks are in [section 10](#10-risks-and-fallbacks). The main levers are a lower deposition temperature, tuning the intrinsic stress, and putting film on both sides.

### Calc 14. Why not a silicon wafer or a glass slide

Film share of the sideways heat for 1 µm AlN ($k$ = 6):

| Substrate | Film share |
|---|---|
| 7.5 µm polyimide | 87% |
| 1 mm glass ($k$ 1.4) | 0.43% |
| 525 µm Si ($k$ 150) | 0.008% |

**Decision:** use a thin, low-conductivity substrate for the camera. Oxidized Si is kept only as the witness piece (thickness, AFM, optional 3ω).

---

## 9. Expected results

**What the camera should see.** Each frame has a film strip above and a bare strip below. The heat visibly spreads farther on AlN, and farther still on thicker AlN.

![Expected IR frames](figures/fig2_expected_ir_frames.png)

**Profiles.** On a log scale every strip is a straight line with slope $-1/L_d$. Single-frame noise is 50 mK, and after averaging it is 0.3 mK. The dashed line shows how much shorter the bare strip would be in air.

![Profiles](figures/fig3_profiles.png)

**Design curves.** These show $L_d$ and the film share vs thickness for $k$ = 3, 6 and 10, and the kinetic-theory link between grain size and $k$.

![Design curves](figures/fig4_design_curves.png)

**Vacuum requirement.**

![Loss vs pressure](figures/fig5_losses_vs_pressure.png)

**Analysis on simulated data, and what a successful result looks like.** The left panel runs the fit code on noisy simulated profiles and gets back the input $k$ values. The right panel shows the **hypothetical** planning result with the calc 6 error bars. It is not data.

![Analysis demo](figures/fig6_analysis_and_expected_result.png)

---

## 10. Risks and fallbacks

| Risk | Sign | Fallback |
|---|---|---|
| One-sided strips curl (calc 13) | The test deposition strip rolls up or will not lie flat when clamped | Lower deposition temperature (AlN can be sputtered below 200 °C, Vaziri 2025); tune the film stress with the Nano3 staff; deposit the same film on both sides so the stress balances; SiN membrane windows. A thicker substrate helps little (12.5 µm still curls to about 2.2 mm) and costs film share |
| $\varepsilon_\text{back}$ differs between AlN and SiO<sub>2</sub> strips (the substrate is partly IR-transparent) | The camera-vs-thermocouple check gives different values | Use each type's own $h_\text{tot}$ for absolute $k$; ratios then carry the $\varepsilon$ error |
| Black coat too thick or uneven | $L_\text{sub}$ on bare strips scatters by more than 3% | Thinner spray coat, weigh the strips, same coat batch for all strips |
| Vacuum not good enough | Gauge above 0.3 Pa, or $L_\text{sub}$ changes with pressure | Borrow a rotary-vane pump; at worst measure in air and treat $h_\text{tot}$ as common (ratios still work, calc 8) |
| Camera resolution | Bare-strip profile shorter than about 10 pixels | Better lens or Ram's camera; thicker films only; a thicker substrate makes $L_\text{sub}$ longer |
| Substrate not allowed in the Nano3 tool | Nano3 says no | Different substrate; SiN membrane windows |
| AlN much better than planned ($k$ ≥ 30 like some sputtered films, Song 2022) | $L_d$ of the 4 µm strip approaches the 10 mm span | Fit the sinh profile (the cold clamp is a known boundary); thinner films still give clean exponentials; a good problem to have |
| Film thinner than planned | The witness piece reads low | The thickness series still works; $t_\text{film}$ comes from the witness piece |
| No 3ω setup | PB's lab cannot host it | Optional; the in-plane study stands alone |

---

## 11. Earlier thermal models (why AlN films matter)

Before the capstone we built 3D finite-volume thermal models of AI packages, a GPU with HBM stacks on an interposer under a lid and cold plate. The code, results and figures are in [`sims/pkg-thermal`](sims/pkg-thermal), and its README explains how to run them. Main results:

- **Die period:** in one hybrid-bonded DRAM die period, 86% of the vertical heat resistance is in the SiO<sub>2</sub>-type films: BEOL dielectric, backside passivation and bond dielectric. An AlN TSV liner changes it by only 0.8%. AlN in all of these films cuts it from 1.73 to 0.44 K·mm²/W.

![Die period resistance](sims/pkg-thermal/figs/v2/period_R.png)

- **16-high stack:** the hottest DRAM rise goes from 20.8 K (hybrid bond, SiO<sub>2</sub> films) to 16.6 K with AlN in all films.

![Stack cases](sims/pkg-thermal/figs/v2/stack_cases.png)

- **Full package (1000 W GPU, 16-high HBM):** the hottest DRAM goes from 78.3 °C to 72.9 °C with all-AlN films (74.3 °C if film $k$ = 5, 72.1 °C if $k$ = 60). In a 1200 W, 20-high case AlN brings the DRAM under the 85 °C refresh limit.
- **Key unknown:** the conductivity of AlN films 0.1 to 1 µm thick. This project measures it.

---

## 12. Team

| Person | Main tasks (suggested owners in the plan) |
|---|---|
| Osama | Materials and equipment access, depositions in Nano3 |
| Max | IR camera: model, raw export, calibration, $\varepsilon_\text{back}$, all IR measurements |
| Rohan | Rig design and build, film characterization, optional 3ω |
| Ilya | Analysis code and analysis, depositions in Nano3 |
| PB (advisor) | Substrate choice, vacuum chamber, 3ω and lab access |

Meeting notes with PB, with the plan updated to this version, are in [`team/PB_notes.md`](team/PB_notes.md).

---

## 13. Repo map and how to run

```
README.md                  this document: description, status, diagrams, all calculations
model/
  params.py                every planning number (edit here; everything else follows)
  calc.py                  prints calculations 1 to 14 in this README
  analysis.py              analysis code: rise map, width average, ln fit, k_film, ratio, error budget (also a CLI)
  figures.py               makes figures/fig1 to fig6 and the synthetic example data in data/
data/                      synthetic example profiles (CSV) for trying analysis.py
figures/                   figures used in this README
team/                      updated plan + Gantt (xlsx and its builder), PB meeting notes
sims/pkg-thermal/          earlier 3D package / stack / die-period thermal models, results (.jsonl), figures, videos
history/                   superseded versions: proposals, project definitions, old project page, slides, LabObot case
```

```bash
pip install -r requirements.txt
python model/calc.py            # all numbers in section 8
python model/figures.py         # regenerate figures/ and data/
python model/analysis.py data/synthetic_aln_1um.csv --bare data/synthetic_bare.csv --t-film 1
python team/build_gantt.py      # regenerate team/NANO120A_plan.xlsx
```

`analysis.py` takes a CSV with columns `x_mm, theta_K` (the width-averaged rise along one strip), plus the bare strip from the same frame and the film thickness in µm. `--eps-back` sets the measured back emissivity.

---

## 14. References

Papers are cited here, not included in the repo.

- S. Vaziri et al., "AlN: An Engineered Thermal Material for 3D Integrated Circuits," *Adv. Funct. Mater.* 35, 2402662 (2025), [doi:10.1002/adfm.202402662](https://doi.org/10.1002/adfm.202402662). AlN sputtered below 200 °C on SiO<sub>2</sub>; in-plane and cross-plane $k$ vs texture and grain size.
- D. Go et al., "Chiplet Encapsulation and Planarization with 100 μm Deep Gaps Using AlN Powder Spray + Sputter Hybrid Deposition," *Adv. Eng. Mater.* 28, e202502821 (2026).
- Perez et al. (Kummel and Goodson groups), cross-plane $k$ of sputtered AlN on Si vs thickness, *ACS Nano* (2023), [doi:10.1021/acsnano.3c05485](https://doi.org/10.1021/acsnano.3c05485).
- Song et al., AlN film thermal conductivity vs thickness, *J. Appl. Phys.* (2022).
- R. J. Corruccini, "Gaseous heat conduction at low pressures and temperatures," *Vacuum* 7-8 (1959), used in calc 8.
- S. Timoshenko, "Analysis of bi-metal thermostats," *J. Opt. Soc. Am.* 11, 233 (1925), used in calc 13.
- Fin equation and radiation exchange: any heat-transfer text (Incropera, *Fundamentals of Heat and Mass Transfer*).
- More literature notes for the package models: [`sims/pkg-thermal/lit/LIT.md`](sims/pkg-thermal/lit/LIT.md).
