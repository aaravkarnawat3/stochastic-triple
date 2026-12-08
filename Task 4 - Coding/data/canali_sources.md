# Canali et al. (1975): where the 300 K electron data come from

The experimental drift velocities used in this project are digitised from the figure in the
original paper. No published fit was used in their place.

**Paper.** C. Canali, G. Majni, R. Minder, G. Ottaviani, "Electron and Hole Drift Velocity
Measurements in Silicon and Their Empirical Relation to Electric Field and Temperature,"
*IEEE Trans. Electron Devices*, Nov. 1975, pp. 1045–1047 (Correspondence).

**File.** `data/canali_source/Canali_1975.pdf`, added on 2026-10-08,
sha256 `304d3a8d45f62404663059762313e79a1a8957fad15d215e6343f68e0105728f`.
It has three pages, each a 300 dpi 1-bit scan with an OCR text layer.

Before the PDF was available I tried to get the paper or its data online, but none of these could
be reached from the machine I was working on (HTTP 403 or DNS failure):
ieeexplore.ieee.org/document/1478107, arxiv.org/abs/1007.4432, arxiv.org/pdf/1007.4432,
apps.dtic.mil/sti/pdfs/ADA162743.pdf, allpix-squared.docs.cern.ch/docs/06_models/02_carrier_mobility/,
iue.tuwien.ac.at/phd/ayalew/node67.html, www.ioffe.ru/SVA/NSM/Semicond/Si/electric.html,
doi.org, www.semanticscholar.org, core.ac.uk, web.archive.org.

## What the paper gives

The paper has no table of v_d(E) points; Table I only lists the parameters of the Eq. (1) fit.
The points were therefore digitised from **Fig. 1(a)** (p. 1046), panel "Si-electrons", top curve
labelled "300 °K".

Quotes below are transcribed from the page images. The OCR text is included for the field
direction so it can be cross-checked.

**Field direction** (p. 1045, right column; checked on the scan):

> "The data shown as points in Fig. 1 have been obtained from three different samples. The
> maximum electric field, applied parallel to ⟨111⟩ axis was 6·10⁴ V/cm, high enough to
> approach the saturation drift velocity only for electrons at room temperature."

OCR layer (pdftotext, page 1): "three different samples. The maximum electric field, applied
parallel … to (111 ) axis was 6 . lo4 V/cm, high enough to approach the satura- tion drift
velocity only for electrons a t room temperature."

So the `direction` column in `canali_300K.csv` is `<111>`.

**Fit formula** (p. 1045): "the best results were obtained using the following formula:
v_d = μ E / [1 + (E/E_c)^β]^(1/β) (1) where μ is the low field mobility and E_c, β are fitting
parameters. E_c is related to the saturation drift velocity by v_s = μE_c."

**Stated mobility and saturation velocity** (p. 1046, Table I, "Best Fitting Parameters Used to
Interpret the Experimental Data Using (1)", electrons, row 300):

> "300   1.30   7240   1450   1.05·10⁷"  (columns T (K), β, E_c (V/cm), μ (cm²/V·s), v_s (cm/s))

That is μ = 1450 cm²/V·s and v_s = 1.05·10⁷ cm/s for the Eq. (1) fit to the 300 K electrons.

**Accuracy** (p. 1045): "In our case, the maximum error is ±5 percent." Table II (p. 1046),
electrons at 300 K, Eq. (1): mean square deviation 3.2 %, maximum deviation 7.3 %.

## How the points were digitised

Script `code/digitise_canali.py`; log `outputs/logs/digitise_canali_final.log`; calibration and
pixel coordinates in `data/canali_digitisation_log.csv`; overlay in
`figures/canali_digitisation_check.png`.

- The embedded scan of page 2 is used at its native 300 dpi and deskewed by the mean angle of
  the frame lines (log row `deskew_deg`).
- The E axis is calibrated in log space from the labelled ticks 10³, 10⁴ and 10⁵ V/cm, each tied
  to its printed label. The v axis uses the labelled ticks 10⁷ and 10⁶ cm/s of the 300 K panel.
- Every labelled tick is recovered to within 2 % (rows `tick_labelled*` in the log). The
  unlabelled minor ticks are also all within 2 % (rows `tick_minor_check`).
- 38 points are kept (rows `point`, ids C01–C38, the same as `point_id` in `canali_300K.csv`).
  15 blobs were rejected: dots of the 370 K curve and pieces of label text.
- The μ0 and v_sat targets used in the simulator check are not taken from Table I. They are
  computed by fitting Eq. (1) to `canali_300K.csv` (see `code/targets.jl`), and the Table I
  values above are reported next to them.
- As a cross-check (not used as a source), the earlier 36-point digitisation in my literature
  notes (*Task 1 - Literature Notes/Canali 1975 Si electrons 300K.csv*) matches 36 of the 38 points: median
  offsets −0.9 % in E and +1.1 % in v, at most 2.0 % and 2.4 %. The two extra points, C05 and
  C12, are dots that are clearly on the scan (C12 has a 1-pixel pinhole).
