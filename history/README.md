# History: earlier versions of the project

These files are kept to show how the project got to its current form. They are **superseded**: the current plan is the [main README](../README.md). Older files say "Kapton" for the substrate; the current plan says "substrate", because the choice is still open.

| File | Date | What it is | Why it was superseded |
|---|---|---|---|
| [`proposals/2026-10-30_HBM_thermal_stack_upload.md`](proposals/2026-10-30_HBM_thermal_stack_upload.md) | Oct 29 | First concept: AlN bond layers, Cu spreader and a SiC interposer in an HBM stack, with literature and patents | Concept only; the models came next |
| [`proposals/2026-10-30_AlN_detailed_report.pdf`](proposals/2026-10-30_AlN_detailed_report.pdf) | Oct 30 | Detailed report (34 pages): AlN in place of the SiO<sub>2</sub>-type films, converted in stages, backed by the models in [`sims/pkg-thermal`](../sims/pkg-thermal) | Narrowed to measuring the films |
| [`proposals/2026-10-31_AlN_films_short_proposal.pdf`](proposals/2026-10-31_AlN_films_short_proposal.pdf) | Oct 31 | Short proposal: grow low-temperature AlN films and measure their conductivity | The topic the capstone kept |
| [`proposals/2026-11-12_BEOL_AlN_thermal_films_proposal.pdf`](proposals/2026-11-12_BEOL_AlN_thermal_films_proposal.pdf) | Nov 12 | Research proposal: sputter recipes for 30 to 300 nm AlN on oxide and Cu, measured by TDTR, fed into the stack model | Needs TDTR and a research chamber; the capstone needed a method a student team can run (IR camera) |
| [`project_definitions/v1_2026-12-02_spincoat_epoxy.md`](project_definitions/v1_2026-12-02_spincoat_epoxy.md) | Dec 2 | Capstone v1: spin-coated AlN- and h-BN-filled epoxy films, in-plane k with an IR camera | Switched to deposited thin films |
| [`presentation/design_pathway.pptx`](presentation/design_pathway.pptx) (and `.pdf`) | early Dec | Design pathway slides for v1 (spin-coated filled epoxy) | Same as v1 |
| [`project_definitions/v2_2026-12-12_pecvd_kapton_angstrom.md`](project_definitions/v2_2026-12-12_pecvd_kapton_angstrom.md) | Dec 12 | v2: PECVD AlN thickness series on Kapton, Ångström (lock-in) method, steel reference, $k$ from the slope of conductance vs thickness | Replaced by the steady-state decay length per strip, SiO<sub>2</sub> vs AlN, no steel |
| [`project_page_draft3_2026-12-12.html`](project_page_draft3_2026-12-12.html) | Dec 12 | Project page draft 3: one-sided AlN deposited by us in Nano3, oxidized Si witness pieces | Still Ångström, steel strip, slope method |
| [`principles_v1_two_sided.py`](principles_v1_two_sided.py) | Dec 12 | First physics checks (fin decay length, radiation, resolution) for two-sided coated strips | Replaced by [`model/calc.py`](../model/calc.py) (one coated face, $h_\text{tot}$) |
| [`labobot/case-aln-hbm-films/`](labobot/case-aln-hbm-films) | Oct 30 to 31 | The early study written up as a LabObot case: the TSV-liner idea, the pivot to the flat films (86% of a die period's resistance), and the planned film experiment | Record of the research route |
