"""Digitise the 300 K electron points of Canali et al. (1975), Fig. 1(a).

Input : data/canali_source/Canali_1975.pdf (page 2 is journal p. 1046, a 300 dpi 1-bit scan)
Output: data/canali_300K.csv, data/canali_digitisation_log.csv,
        figures/canali_digitisation_check.png

Steps:
  1. take the embedded scan of the page and deskew it using the frame lines;
  2. calibrate both log axes from the labelled major ticks;
  3. find the data dots with a morphological opening;
  4. keep the dots close to the 300 K curve and write their (E, v).

Acceptance check (chosen before running): every labelled tick must be recovered from the
calibration to within 2 % of its label. The script exits with code 2 otherwise.

Usage: python3 -I code/digitise_canali.py [project root]
"""
import csv, datetime, hashlib, os, sys
import numpy as np
import fitz                                   # PyMuPDF
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))
PDF = os.path.join(ROOT, "data", "canali_source", "Canali_1975.pdf")
OUT_CSV = os.path.join(ROOT, "data", "canali_300K.csv")
OUT_LOG = os.path.join(ROOT, "data", "canali_digitisation_log.csv")
OUT_PNG = os.path.join(ROOT, "figures", "canali_digitisation_check.png")
TODAY = datetime.date.today().isoformat()
TOL_TICK = 0.02                               # labelled ticks must be within 2 %

# Where to look for the Fig. 1(a) frame on the page scan (pixels at 300 dpi), found by looking at the image
WIN = dict(x0=240, x1=1260, y0=130, y1=1250)
PANEL_300K = dict(x0=386, x1=1078, y0=181, y1=520)   # inside the frame, above the 300 K axis break
DOT_RADIUS = 3                                # opening disk: removes the ~3 px fitted line, ticks and text strokes
PINHOLE_MAX = 10                              # fill holes <= 10 px first (one dot near 1e3 V/cm has a scan pinhole)
BAND_PX = 30                                  # keep blobs within 30 px (0.145 decade) of the 300 K Eq. (1) curve
TABLE_I_300K = dict(beta=1.30, Ec=7240.0, mu=1450.0)  # Table I, p. 1046, electrons at 300 K; only used to pick the curve


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load_page(pdf, pno=1):
    doc = fitz.open(pdf)
    xref = doc[pno].get_images(full=True)[0][0]
    pix = fitz.Pixmap(doc, xref)
    a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, 0]
    return a < 128                            # True = ink


def line_fit(ink, axis, guess, span):
    """Fit a frame line near `guess`; axis='v' -> x(y), axis='h' -> y(x). Returns slope."""
    pts = []
    for s in span:
        prof = ink[s, guess - 15:guess + 16] if axis == "v" else ink[guess - 15:guess + 16, s]
        idx = np.where(prof)[0]
        if len(idx):
            pts.append((s, guess - 15 + idx.mean()))
    p = np.polyfit(*np.array(pts).T, 1)
    return p[0]


def deskew(ink):
    sub = ink[WIN["y0"]:WIN["y1"], WIN["x0"]:WIN["x1"]]
    # left/right vertical and top/bottom horizontal frame lines (positions from column/row ink sums)
    cols = WIN["x0"] + np.argsort(sub.sum(0))[::-1][:40]
    rows = WIN["y0"] + np.argsort(sub.sum(1))[::-1][:40]
    xl, xr = int(cols.min()) + 2, int(cols.max()) - 2
    yt, yb = int(rows.min()) + 2, int(rows.max()) - 2
    s = [line_fit(ink, "v", xl, range(yt + 20, yb - 20, 7)), line_fit(ink, "v", xr, range(yt + 20, yb - 20, 7))]
    h = [line_fit(ink, "h", yt, range(xl + 20, xr - 20, 7)), line_fit(ink, "h", yb, range(xl + 20, xr - 20, 7))]
    # vertical lines: x = c + s*y (s<0 for a clockwise skew); horizontal: y = c + h*x
    ang = np.degrees(np.mean(np.arctan([-s[0], -s[1], h[0], h[1]])))
    rot = ndi.rotate(ink.astype(np.uint8), ang, reshape=False, order=0).astype(bool)
    return rot, ang, dict(left=s[0], right=s[1], top=h[0], bottom=h[1])


def frame(rot):
    sub = rot[WIN["y0"]:WIN["y1"], WIN["x0"]:WIN["x1"]]
    cs, rs = sub.sum(0), sub.sum(1)
    xs = WIN["x0"] + np.argsort(cs)[::-1][:6]; ys = WIN["y0"] + np.argsort(rs)[::-1][:6]
    xl = int(np.median(xs[xs < xs.mean()])); xr = int(np.median(xs[xs > xs.mean()]))
    yt = int(np.median(ys[ys < ys.mean()])); yb = int(np.median(ys[ys > ys.mean()]))
    return xl, xr, yt, yb


def tick_groups(rot, xl, xr, yt, yb):
    def run(x, y, dx, dy):
        n = 0
        while rot[y, x] and n < 80:
            n += 1; x += dx; y += dy
        return n
    def groups(pos, val, thr):
        out, cur = [], []
        for p, v in zip(pos, val):
            if v >= thr:
                cur.append((p, v))
            elif cur:
                out.append(cur); cur = []
        if cur:
            out.append(cur)
        return [(float(np.average([c[0] for c in g], weights=[c[1] for c in g])), max(c[1] for c in g)) for g in out]
    xs = np.arange(xl + 3, xr - 2); bottom = groups(xs, [run(x, yb - 3, 0, -1) for x in xs], 6)
    ys = np.arange(yt + 3, yb - 2); left = groups(ys, [run(xl + 3, y, 1, 0) for y in ys], 6)
    return bottom, left


def nearest(groups, guess, minlen):
    c = [g for g in groups if g[1] >= minlen]
    return min(c, key=lambda g: abs(g[0] - guess))


def main():
    pdf_hash = sha256(PDF)
    ink = load_page(PDF, 1)
    rot, ang, slopes = deskew(ink)
    xl, xr, yt, yb = frame(rot)
    bottom, left = tick_groups(rot, xl, xr, yt, yb)

    # Labelled major ticks. The E axis is labelled 10^2 (at the left frame corner), 10^3, 10^4 and 10^5;
    # the v axis of the 300 K panel 10^7 (top) and 10^6. Each label is found as a cluster of ink below or
    # left of the axis and tied to the nearest long tick (>= 13 px). The 5x ticks are long too, so it is
    # the label position that tells us which tick is a decade.
    def label_blobs(region, off_x, off_y, min_ink):
        lab_, _ = ndi.label(ndi.binary_dilation(region, iterations=6))
        out = []
        for s in ndi.find_objects(lab_):
            if region[s].sum() >= min_ink:
                out.append(((s[1].start + s[1].stop) / 2 + off_x, (s[0].start + s[0].stop) / 2 + off_y))
        return out
    Elab = sorted(label_blobs(rot[yb + 6:yb + 32, xl - 30:xr + 50], xl - 30, yb + 6, 100))
    assert len(Elab) == 4, f"expected 4 E-axis labels, found {len(Elab)}"
    longE = [g for g in bottom if g[1] >= 13]
    xE = np.array([min(longE, key=lambda g: abs(g[0] - lx))[0] for lx, _ in Elab[1:]])
    lE = np.array([3.0, 4.0, 5.0])
    bE, aE = np.polyfit(lE, xE, 1)                     # x = aE + bE*log10(E)
    Vlab = sorted(label_blobs(rot[yt:PANEL_300K["y1"], xl - 40:xl - 2], xl - 40, yt, 120), key=lambda t: t[1])
    assert len(Vlab) == 2, f"expected 2 v-axis labels in the 300 K panel, found {len(Vlab)}"
    longV = [g for g in left if g[1] >= 13]
    yV = np.array([min(longV, key=lambda g: abs(g[0] - ly))[0] for _, ly in Vlab]); lV = np.array([7.0, 6.0])
    bV, aV = np.polyfit(lV, yV, 1)                      # y = aV + bV*log10(v)  (bV < 0)
    E_of_x = lambda x: 10 ** ((x - aE) / bE)
    v_of_y = lambda y: 10 ** ((y - aV) / bV)
    x_of_E = lambda E: aE + bE * np.log10(E)
    y_of_v = lambda v: aV + bV * np.log10(v)

    tick_rows = []
    ok = True
    for lab, x in zip(lE, xE):
        rec = E_of_x(x); err = rec / 10 ** lab - 1; ok &= abs(err) <= TOL_TICK
        tick_rows.append(("tick_labelled", f"E=1e{int(lab)} V/cm", 10 ** lab, x, yb, rec, err))
    rec = E_of_x(xl); err = rec / 100 - 1                # the 10^2 label sits at the frame corner; also within 2 %
    ok &= abs(err) <= TOL_TICK
    tick_rows.append(("tick_labelled_corner", "E=1e2 V/cm at left frame", 100.0, xl, yb, rec, err))
    for (lx, ly), lab in zip(Elab, ("10^2", "10^3", "10^4", "10^5")):
        tick_rows.append(("label_glyph", f"E label {lab}", 0.0, lx, ly, 0.0, 0.0))
    for (lx, ly), lab in zip(Vlab, ("10^7", "10^6")):
        tick_rows.append(("label_glyph", f"v label {lab}", 0.0, lx, ly, 0.0, 0.0))
    for lab, y in zip(lV, yV):
        rec = v_of_y(y); err = rec / 10 ** lab - 1; ok &= abs(err) <= TOL_TICK
        tick_rows.append(("tick_labelled", f"v=1e{int(lab)} cm/s", 10 ** lab, xl, y, rec, err))
    # Unlabelled minor ticks give an independent check of the log-axis calibration (also reported against 2 %)
    minor_ok = True
    for m in range(2, 10):
        for dec in (2, 3, 4):
            Ex = m * 10 ** dec
            if E_of_x(xl + 3) < Ex < E_of_x(xr - 3):
                g = nearest(bottom, x_of_E(Ex), 5)
                if abs(g[0] - x_of_E(Ex)) < 6:
                    rec = E_of_x(g[0]); err = rec / Ex - 1; minor_ok &= abs(err) <= TOL_TICK
                    tick_rows.append(("tick_minor_check", f"E={m}e{dec} V/cm", Ex, g[0], yb, rec, err))
    for m in range(2, 10):
        for dec in (5, 6):
            vx = m * 10 ** dec
            if v_of_y(PANEL_300K["y1"]) < vx < v_of_y(yt + 3):
                g = nearest(left, y_of_v(vx), 5)
                if abs(g[0] - y_of_v(vx)) < 6:
                    rec = v_of_y(g[0]); err = rec / vx - 1; minor_ok &= abs(err) <= TOL_TICK
                    tick_rows.append(("tick_minor_check", f"v={m}e{dec} cm/s", vx, xl, g[0], rec, err))

    # Dots: an opening with a disk removes the fitted line, the ticks and the text strokes
    p = PANEL_300K
    sub = rot[p["y0"]:p["y1"], p["x0"]:p["x1"]]
    # Pass A opens the raw scan. Pass B does the same after filling holes of <= PINHOLE_MAX px, because a pinhole
    # in one dot near 1e3 V/cm stops the disk from fitting. A blob from pass B is only added if no pass-A blob is
    # within 6 px and its area is at most 1.5x the median pass-A area (filling can join touching dots, and such
    # merged blobs always have a pass-A neighbour).
    r = DOT_RADIUS; yy, xx = np.mgrid[-r:r + 1, -r:r + 1]; dsk = (xx ** 2 + yy ** 2) <= r * r
    def blobs_of(img):
        op_ = ndi.binary_opening(img, structure=dsk)
        lab_, n_ = ndi.label(op_)
        ar = ndi.sum(op_, lab_, range(1, n_ + 1)); cm = ndi.center_of_mass(op_, lab_, range(1, n_ + 1))
        return [(c[1] + p["x0"], c[0] + p["y0"], a) for a, c in zip(ar, cm)]
    A = blobs_of(sub)
    holes = ndi.binary_fill_holes(sub) & ~sub
    hl, nh = ndi.label(holes)
    small = [i + 1 for i, a in enumerate(ndi.sum(holes, hl, range(1, nh + 1))) if a <= PINHOLE_MAX] if nh else []
    B = blobs_of(sub | np.isin(hl, small))
    medA = float(np.median([b[2] for b in A]))
    filled = [b for b in B if b[2] <= 1.5 * medA and min(np.hypot(b[0] - a[0], b[1] - a[1]) for a in A) > 6]
    raw_blobs = A + filled
    T = TABLE_I_300K
    eq1 = lambda E: T["mu"] * E / (1 + (E / T["Ec"]) ** T["beta"]) ** (1 / T["beta"])
    blobs = [(x, y, a, y - y_of_v(eq1(E_of_x(x)))) for x, y, a in raw_blobs]
    keep = sorted([b for b in blobs if abs(b[3]) <= BAND_PX], key=lambda b: b[0])
    rejected = [b for b in blobs if abs(b[3]) > BAND_PX]

    # map deskewed coordinates back to the original scan (rotation about the image centre)
    H, W = ink.shape; c0 = np.array([(W - 1) / 2, (H - 1) / 2]); th = np.radians(ang)
    def to_orig(x, y):
        dx, dy = x - c0[0], y - c0[1]
        # ndi.rotate(angle) rotates the content by +angle, so apply the inverse
        xo = c0[0] + dx * np.cos(th) - dy * np.sin(th)
        yo = c0[1] + dx * np.sin(th) + dy * np.cos(th)
        return xo, yo

    pts = []
    for i, (x, y, a, dist) in enumerate(keep, 1):
        xo, yo = to_orig(x, y)
        pts.append(dict(pid=f"C{i:02d}", x=x, y=y, xo=xo, yo=yo, area=int(a), E=E_of_x(x), v=v_of_y(y), dist=dist))

    # write data/canali_300K.csv
    method = "Route 1: digitised from Fig. 1(a) 300 K points (300 dpi scan; log-axis calibration; dot centroids)"
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f, quoting=csv.QUOTE_MINIMAL)
        w.writerow(["point_id", "E_Vcm", "v_cms", "direction", "figure_or_table", "page", "digitised_by", "date", "method"])
        for q in pts:
            w.writerow([q["pid"], f"{q['E']:.4g}", f"{q['v']:.4g}", "<111>", "Fig. 1(a) 300 K electrons", 1046,
                        "code/digitise_canali.py", TODAY, method])

    # write data/canali_digitisation_log.csv
    with open(OUT_LOG, "w", newline="") as f:
        w = csv.writer(f, quoting=csv.QUOTE_MINIMAL)
        w.writerow(["record", "key", "value", "x_px", "y_px", "x_px_orig", "y_px_orig", "recovered", "rel_err",
                    "area_px", "E_Vcm", "v_cms", "note"])
        w.writerow(["meta", "source_pdf", "data/canali_source/Canali_1975.pdf", "", "", "", "", "", "", "", "", "",
                    f"sha256={pdf_hash}; page index 1 = journal p. 1046; embedded 300 dpi 1-bit scan"])
        w.writerow(["meta", "deskew_deg", f"{ang:.4f}", "", "", "", "", "", "", "", "", "",
                    "mean of 4 frame-line angles; slopes " + "; ".join(f"{k}={v:.6f}" for k, v in slopes.items())])
        w.writerow(["meta", "frame_px", f"left={xl}; right={xr}; top={yt}; bottom={yb}", "", "", "", "", "", "", "", "", "", "deskewed"])
        w.writerow(["meta", "calib_E", f"x = {aE:.4f} + {bE:.4f}*log10(E)", "", "", "", "", "", "", "", "", "",
                    "least squares on labelled ticks 1e3,1e4,1e5 V/cm"])
        w.writerow(["meta", "calib_v", f"y = {aV:.4f} + {bV:.4f}*log10(v)", "", "", "", "", "", "", "", "", "",
                    "labelled ticks 1e7 and 1e6 cm/s of the 300 K panel"])
        w.writerow(["meta", "tick_rule", f"|rel_err| <= {TOL_TICK}", "", "", "", "", "", "",
                    "", "", "", f"labelled ticks {'PASS' if ok else 'FAIL'}; minor ticks {'PASS' if minor_ok else 'FAIL'}"])
        w.writerow(["meta", "dot_extraction", f"pinholes <= {PINHOLE_MAX}px filled, then opening disk r={DOT_RADIUS}px; band {BAND_PX}px around Table I Eq.(1) 300 K curve",
                    "", "", "", "", "", "", "", "", "", f"{len(blobs)} blobs in panel; {len(pts)} kept; {len(rejected)} rejected; pass-B (pinhole) additions: " +
                    "; ".join(f"({a:.1f},{b:.1f}) area {c:.0f}px" for a, b, c in filled)])
        for t in tick_rows:
            xo, yo = to_orig(t[3], t[4])
            if t[0] == "label_glyph":
                w.writerow([t[0], t[1], "", f"{t[3]:.2f}", f"{t[4]:.2f}", f"{xo:.2f}", f"{yo:.2f}", "", "", "", "", "",
                            "centre of printed label glyph cluster"])
                continue
            w.writerow([t[0], t[1], f"{t[2]:.6g}", f"{t[3]:.2f}", f"{t[4]:.2f}", f"{xo:.2f}", f"{yo:.2f}",
                        f"{t[5]:.6g}", f"{t[6]:+.5f}", "", "", "", ""])
        for q in pts:
            w.writerow(["point", q["pid"], "", f"{q['x']:.2f}", f"{q['y']:.2f}", f"{q['xo']:.2f}", f"{q['yo']:.2f}",
                        "", "", q["area"], f"{q['E']:.4g}", f"{q['v']:.4g}", f"offset from Eq.(1) curve {q['dist']:+.1f}px"])
        for b in rejected:
            xo, yo = to_orig(b[0], b[1])
            w.writerow(["rejected_blob", "", "", f"{b[0]:.2f}", f"{b[1]:.2f}", f"{xo:.2f}", f"{yo:.2f}", "", "",
                        int(b[2]), f"{E_of_x(b[0]):.4g}", f"{v_of_y(b[1]):.4g}", f"offset {b[3]:+.1f}px (other curve or text)"])

    # overlay: the extracted points, re-plotted from (E, v) through the inverse calibration
    os.makedirs(os.path.dirname(OUT_PNG), exist_ok=True)
    crop = rot[WIN["y0"]:1160, WIN["x0"]:WIN["x1"]]
    fig, ax = plt.subplots(figsize=(9, 10), dpi=150)
    ax.imshow(~crop, cmap="gray", extent=(WIN["x0"], WIN["x1"], 1160, WIN["y0"]))
    ax.plot([x_of_E(q["E"]) for q in pts], [y_of_v(q["v"]) for q in pts], "o", mfc="none", mec="red", ms=7, mew=1.2,
            label=f"digitised 300 K points re-plotted from (E, v), n={len(pts)}")
    ax.plot([b[0] for b in rejected], [b[1] for b in rejected], "x", color="orange", ms=6, label="rejected blobs")
    ax.plot(xE, [yb] * 3, "b^", ms=8, label="labelled E ticks 1e3,1e4,1e5")
    ax.plot([xl, xl], yV, "b>", ms=8, label="labelled v ticks 1e7,1e6")
    ax.set_title(f"Canali 1975 Fig. 1(a) p.1046 (deskewed {ang:.3f} deg): digitisation check")
    ax.legend(loc="center right", fontsize=7)
    ax.set_xlabel("x (px, 300 dpi)"); ax.set_ylabel("y (px)")
    fig.tight_layout(); fig.savefig(OUT_PNG); plt.close(fig)

    print(f"deskew {ang:.4f} deg; frame {xl},{xr},{yt},{yb}")
    print(f"calib E: x = {aE:.3f} + {bE:.3f} log10E ; calib v: y = {aV:.3f} + {bV:.3f} log10v")
    for t in tick_rows:
        if t[0] == "label_glyph":
            print(f"  {t[0]:20s} {t[1]:24s} at ({t[3]:.1f}, {t[4]:.1f})")
        else:
            print(f"  {t[0]:20s} {t[1]:24s} recovered {t[5]:.5g}  rel_err {t[6]:+.4f}")
    print(f"blobs {len(blobs)}, kept {len(pts)}, rejected {len(rejected)}; pinholes filled {filled}")
    print(f"labelled-tick 2% rule: {'PASS' if ok else 'FAIL'}; minor ticks: {'PASS' if minor_ok else 'FAIL'}")
    if not ok:
        sys.exit(2)


if __name__ == "__main__":
    main()
