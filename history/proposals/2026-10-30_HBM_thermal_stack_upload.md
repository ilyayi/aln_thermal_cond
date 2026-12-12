# Proposed HBM Thermal Stack: AlN Bond Layers, Cu Spreader, SiC Interposer

Oct 29, 2026 · @Il Ya

## Purpose and reader brief

The proposal: use thin aluminum nitride (AlN) as the heat-conducting electrical insulator inside an HBM stack, with copper doing the lateral spreading and a silicon carbide (SiC) interposer underneath. AlN sits in two places: as the bond layer between stacked dies, and under a copper spreader on the base die. Status is concept only: no simulation, fabrication or measurement has been done.

This doc is written for a model picking up the work with no prior context. It was prepared for Ilya Mazalov (NanoEngineering, UC San Diego), who was asked to evaluate AlN between silicon layers, specifically Si/AlN/Si and Si/AlN/Cu.

The one idea to carry forward: thin AlN is a vertical (through-thickness) thermal win, not a lateral spreader. Every placement below follows from that.

Conventions: "thin" means under about 2 µm. k is thermal conductivity in W/m·K. Vertical resistances are per unit area, in m²·K/W.

## The problem

The HBM base (interface) die has the highest power density in the stack but sits at the bottom, farthest from the cold plate. Its heat must cross every DRAM die above it to escape.

- **Main bottleneck:** the polymer-filled gaps between dies (molded underfill or non-conductive film), not the silicon or the TSVs.
- **Neighbour heating:** lateral coupling from the GPU on the shared interposer can dominate HBM thermal stress.
- **Power density:** HBM4 heat densities are reported to exceed 500 W/cm².
- **Stack height:** JEDEC HBM4 (April 2025) supports 16-high stacks, 32 Gb dies, 64 GB per cube.
- **Limit:** DRAM junction temperature limit is about 95 °C.
- **Hotspots:** a 2024 Huawei patent reports up to about 24 °C in-plane temperature difference on an HBM2 bottom die.
- **Trend:** HBM5 is projected at about 120 W per stack with 16 dies. Current AI interposers are already about 5.5× the 858 mm² reticle limit, heading to 9× and beyond.

## Proposed stack, layer by layer

Each material is placed where its strength counts: copper spreads sideways, thin AlN carries heat through insulating gaps, TSVs carry it up, and thick SiC spreads across the package. Layers are listed top to bottom; thicknesses are targets, not validated values.

| Layer (top to bottom) | Material | Thickness | Job | Status |
| --- | --- | --- | --- | --- |
| Cold plate | Liquid-cooled metal | Package scale | Removes all heat | Shipping (direct-to-chip liquid cooling) |
| Dummy die | Silicon | Tens of µm | Extra spreading area at the top; matches GPU height | Patented (Micron) |
| Thermal TSVs | Copper | Through every DRAM die | Vertical highway from base-die spreader to cold plate, bypassing DRAM circuits | Patented (Micron); similar to iHBM / HPB plans |
| DRAM dies (×N, up to 16) | Silicon | \~40 µm each | Memory | Shipping |
| Bond layer between each die pair | AlN (in a hybrid-bond stack) | \~0.1–1 µm | Replaces polymer or oxide gap; conducts heat vertically while insulating | **Proposed — not in production** |
| Base-die spreader | Copper | A few µm | Pulls heat sideways off base-die hotspots to the thermal TSVs | Patented (Micron, SK hynix) |
| Under-spreader dielectric | AlN | \~0.5 µm | Replaces top oxide; isolates spreader from circuits with far lower vertical resistance | **Proposed — unclaimed in the patents reviewed** |
| Base (logic) die | Silicon | Tens of µm | Logic, PHY; the hottest die | Shipping |
| Interposer | Single-crystal SiC | Wafer thickness | Spreads heat across the whole package under GPU and HBM | Being explored (TSMC; NVIDIA reported) |
| Package substrate | Organic | — | Mechanical, power, I/O | Shipping |

## Core physics: vertical win, not lateral spreader

Lateral spreading scales with k × thickness; vertical resistance scales with thickness ÷ k. Thin AlN loses the first contest to silicon and wins the second against oxide and polymer.

```latex
G_{sheet} = k \, t \qquad R''_{vertical} = t / k
```

**Lateral (sheet conductance, W/K per square):**

- 1 µm AlN at \~70 W/m·K: about 7×10⁻⁵.
- 40 µm thinned DRAM die at \~130 W/m·K: about 5×10⁻³, roughly 75× more.
- Thin AlN adds about 1% lateral spreading wherever bulk silicon is present; a 50 nm film spreads about 1000× less than the die under it.

**Vertical (resistance per area, ×10⁻⁹ m²·K/W):**

| Layer | Resistance |
| --- | --- |
| 100 nm SiO₂ (k ≈ 1.4) | \~71 |
| One interface (thermal boundary) | \~10 |
| 100 nm AlN | \~1.1 |
| 20 nm AlN | \~0.8 |

Swapping 100 nm of oxide for AlN removes about 98% of that layer's resistance even at mediocre k. Against a polymer underfill gap (illustratively \~20 µm at \~0.5 W/m·K, about 4×10⁻⁵ m²·K/W), the gain is orders of magnitude larger. At this scale interfaces dominate over bulk k, so the levers are oxygen content, grain alignment and avoiding an amorphous interlayer.

**Where AlN does spread laterally:** only when thick (tens of µm, e.g. a bonded plate), or where it replaces a poor conductor with no silicon nearby (mold compound, polymer fill around dies).

**Why SiC belongs in the interposer, not the bond layer:** crystalline SiC (2–3× silicon's k) needs growth temperatures far above what a finished die survives. Films deposited at back-end temperatures come out amorphous with low k, and SiC (bandgap \~3.2 eV) insulates less well than AlN (\~6.2 eV). As a full crystalline wafer, though, it provides package-scale lateral spreading. SiCN is already used as a hybrid-bonding dielectric, chosen for bond strength and copper-diffusion blocking, not heat.

**Si/AlN/Si vs Si/AlN/Cu:** in Si/AlN/Si the silicon does the spreading and AlN's effect is purely vertical. In Si/AlN/Cu the copper spreads and AlN isolates it; the AlN–Cu interface carries the CTE mismatch (AlN ≈ Si, Cu much higher).

## AlN thin-film data

Back-end-compatible sputtered AlN reliably reaches about 45–100 W/m·K cross-plane, versus 321 W/m·K for bulk crystal. In-plane k for these films is essentially unmeasured. Bulk AlN: bandgap \~6.2 eV, dielectric constant \~8.5–9.

| Source | Film | Process temp | Cross-plane k (W/m·K) | Note |
| --- | --- | --- | --- | --- |
| [Guo et al., arXiv 2603.07115](https://arxiv.org/pdf/2603.07115) | 600 and 1200 nm sputtered, on Si, SiO, SiN, Al₂O₃ | 400 °C | >45 on all substrates; FEA used 68.7 and 75.8 | 40–60 nm columnar grains; simulated 44% peak-temp cut on a test device; in-plane k not measured |
| [Perez et al., ACS Nano 2023](https://doi.org/10.1021/acsnano.3c05485) | 100 nm–1.7 µm sputtered | <100 °C | \~36–104 for \~600 nm films | Tuned via N₂ partial pressure |
| [Vaziri et al., Adv. Funct. Mater.](https://doi.org/10.1002/adfm.202402662) | Sub-300 nm on SiO₂ | <200 °C | Approaching 90 | Grain alignment is the key variable; XRD proposed as in-line k monitor |
| [Duquenne et al., hal-00866344](https://hal.archives-ouvertes.fr/hal-00866344) | 150–3500 nm, unbalanced magnetron | <300 °C | Up to 170 | 100 nm grains, 0.5 at% O; AlN/Si boundary resistance as low as 1.0×10⁻⁸ m²·K/W. Balanced magnetron: 2–100 |
| [Zhang et al., J. Mater. Chem. A 2023](https://pubs.rsc.org/en/Content/ArticleLanding/2023/TA/D3TA04618D) | Thermal ALD, 2000 cycles | Low | Claimed 240.77 | Treat skeptically; low-temp ALD is usually amorphous or <5 nm grains |
| [US12557651](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/12557651) | ALA seed layer + sputter, sub-0.5 µm | Low | \~70 | Workaround for poor ALD crystallinity |
| [Xu et al., arXiv 1904.00345](https://arxiv.org/pdf/1904.00345) | Theory | — | \~25 at 10 nm, \~110 at 100 nm | All films ≤10 µm fall ≥10% below bulk |

Measurement caveat: some reported k values for films under 300 nm exceed the thin-film theoretical limit, attributed to TDTR fitting error. Use dual-frequency TDTR for cross-plane and beam-offset TDTR for in-plane.

## Prior art and industry

Every approach found uses metal on top of a dielectric for lateral spreading; none names AlN as that dielectric or as the die-to-die bond layer in HBM. That is the white space this proposal targets.

| Work | Who, when | What it does | Material | Relevance |
| --- | --- | --- | --- | --- |
| [US20250031386A1](https://patents.google.com/patent/US20250031386A1/en) | Micron; priority Jul 2023, pending | Metal cooling layer on a dielectric over base-die circuits, feeding dense cooling TSVs up through all DRAM dies; options for mesh layers, layers on DRAM dies, a dummy top die | "Thermally conductive layer"; metal implied; dielectric unnamed | Closest match to the Cu spreader + TSV part |
| [US20210005527A1 / US11114362B2](https://patents.google.com/patent/US20210005527A1/en) | SK hynix; priority Jul 2019, granted Sep 2021 | Floating Al/Cu/carbon-fiber spreader on the hot die routes heat sideways to pillars beside the memory stack; adds a heat-insulation layer between dies to block vertical flow | Spreader: metal; insulation: oxide, nitride, oxynitride, silicone or epoxy | Opposite strategy between dies; spec says the insulation layer may be omitted if the spreader is itself an insulator |
| SK hynix iHBM | Announced May 2026, targets HBM5 | Integrated cooling elements in the base-die D2D PHY area; >30% lower thermal resistance claimed; costs logic area | "Silicon-based", thermally conductive, electrically insulating | AlN fits the description, but the material is not disclosed |
| Samsung HPB (heat path block) | Seen at COMPUTEX 2026; validating on HBM4E, planned HBM5 | Dedicated thermal path around the D2D PHY; copper version in Exynos 2600 AP (\~16% resistance cut) | Silicon-based version explored for HBM | Same placement as option 1 below |
| [US20250140640A1](https://eureka.patsnap.com/triz-case/thermal-layer-3d-ic-heat-spreading) | 3D IC patent | AlN bonding layers paired with diamond-like-carbon spreaders | AlN + DLC | Prior art for AlN as a bond layer in 3D ICs generally; check claim scope before asserting novelty |
| SiC interposer | TSMC exploring; NVIDIA reported for Rubin-generation CoWoS | Single-crystal SiC replaces the silicon interposer | SiC | The interposer layer of this stack; reports, not confirmed |
| Hybrid bonding today | Industry practice | Cu–Cu bonds with oxide or SiCN dielectric; 22.8–47% junction-to-junction resistance cut; Samsung showed it at GTC (Mar 2026) | SiO₂, SiCN | The process AlN would have to slot into |

Three candidate AlN placements, in order of novelty: (1) base-die BEOL/RDL around the D2D PHY, the same play as iHBM and HPB, so it must win on process or integration; (2) bond-layer or underfill replacement between dies, attacking the real bottleneck; (3) thick AlN (tens of µm) as a bonded substrate or GPU–HBM spacer for genuine lateral spreading. The specific unclaimed combination is AlN as the dielectric beneath a metal spreader. No systematic patent sweep beyond these documents has been run.

## Risks and open questions

The biggest unknowns are integration, not thermal physics: whether AlN can be hybrid-bonded and whether its permittivity is acceptable near high-speed I/O.

- **Capacitance:** AlN's dielectric constant (\~8.5–9) is about twice SiO₂'s, adding capacitance next to D2D PHY and TSV signal lines.
- **Bondability:** hybrid bonding is tuned for SiO₂ and SiCN surfaces. AlN's surface chemistry, CMP planarity and bond strength in a Cu–dielectric hybrid bond are open.
- **Interface resistance:** at these thicknesses the AlN/Si and AlN/Cu boundary resistances (\~10⁻⁸ m²·K/W each) can rival the film itself. An amorphous or oxidized interlayer erases the gain.
- **CTE stress:** AlN tracks silicon, but the AlN–Cu interface carries a large mismatch over thermal cycling; delamination risk is unquantified.
- **Film quality at temperature budget:** k depends on grain alignment and oxygen content, which vary strongly with tool and recipe.
- **In-plane k unmeasured:** no source supplies in-plane k for candidate films; it must be measured.
- **Novelty:** iHBM's "silicon-based" insulating elements may already be AlN or similar; US20250140640A1 claims AlN bond layers in 3D ICs. Claim scope needs a proper search.
- **Magnitude unknown:** no model yet quantifies the junction-temperature benefit for a realistic HBM4/HBM5 stack.

## Suggested next steps

The first job is a thermal model that puts a number on the junction-temperature benefit of each AlN placement against today's baseline.

1. **Build a compact 1D/2D resistance model** of one HBM stack: baseline (polymer or oxide gaps, no spreader) vs. each AlN placement (under-spreader only, bond layers only, both). Report peak base-die temperature and hotspot ΔT.
2. **Gather inputs** (not yet supplied): die count and thicknesses, gap and bond-layer thickness, base-die power map including the D2D PHY hotspot, TSV density and pitch, cold-plate boundary condition.
3. **Run FEA** on the best one or two configurations, including GPU–HBM lateral coupling through the interposer, and compare Si vs. SiC interposer.
4. **Sweep the sensitive parameters:** AlN k (30–100 W/m·K), interface resistance (10⁻⁹ to 10⁻⁸ m²·K/W), spreader thickness.
5. **Plan measurements:** dual-frequency TDTR for cross-plane k, beam-offset TDTR for in-plane k, XRD for grain orientation, on Si/AlN/Si and Si/AlN/Cu test stacks.
6. **Check electrical impact:** estimate added capacitance on PHY and TSV lines from εr \~8.5–9.
7. **Run a systematic patent search** on AlN bond dielectrics in hybrid bonding and HBM before claiming novelty.

## Sources

- [TrendForce: AI interposers grow larger, raising HBM4E cooling challenges (Oct 2026)](https://www.trendforce.com/news/2026/10/12/news-ai-interposers-grow-larger-raising-hbm4e-cooling-challenges-how-samsung-sk-hynix-are-responding)
- [Micron US20250031386A1](https://patents.google.com/patent/US20250031386A1/en)
- [SK hynix US20210005527A1 / US11114362B2](https://patents.google.com/patent/US20210005527A1/en)
- [Guo et al., BEOL-compatible AlN thin films, arXiv 2603.07115](https://arxiv.org/pdf/2603.07115)
- [Xu et al., arXiv 1904.00345](https://arxiv.org/pdf/1904.00345)
- [Perez et al., ACS Nano 2023](https://doi.org/10.1021/acsnano.3c05485)
- [Vaziri et al., Adv. Funct. Mater.](https://www.citedrive.com/en/discovery/aln-an-engineered-thermal-material-for-3d-integrated-circuits)
- [Duquenne et al., hal-00866344](https://hal.archives-ouvertes.fr/hal-00866344)
- [Zhang et al., ALD AlN, J. Mater. Chem. A 2023](https://pubs.rsc.org/en/Content/ArticleLanding/2023/TA/D3TA04618D)
- [US12557651, ALA seed + sputtered AlN](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/12557651)
- [US20250140640A1, AlN bonding layer + DLC (PatSnap summary)](https://eureka.patsnap.com/triz-case/thermal-layer-3d-ic-heat-spreading)
- [Multiscale thermal modeling in heterogeneous 3D ICs, arXiv 2604.03290](https://arxiv.org/pdf/2604.03290)
- [Thermal vulnerability of 3D-stacked HBM, arXiv 2509.00633](https://arxiv.org/pdf/2509.00633)
- [KAIST TERA HBM roadmap (3D InCites)](https://www.3dincites.com/2025/07/iftle-635-kaist-tera-hbm-roadmap/)
- [Semiconductor Engineering: thermal issues in hybrid-bonded HBM](https://semiengineering.com/examination-of-thermal-issues-related-to-hybrid-bonding-of-3d-stacked-hbm)
- [PatSnap: HBM4 thermal resistance solutions](https://www.patsnap.com/resources/blog/articles/hbm4-thermal-resistance-solutions-in-stacked-dram/)
- [HBM package thermal/reliability review (PMC)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC13609547/)
- [SemiVision: SiC enters advanced packaging](https://tspasemiconductor.substack.com/p/sic-enters-the-advanced-packaging)
- [XKH: NVIDIA SiC interposer report](https://www.xkh-semitech.com/news/nvidia-processors-switch-heat-dissipation-materials-silicon-carbide-substrate-demand-set-to-explode%E2%80%8B)
