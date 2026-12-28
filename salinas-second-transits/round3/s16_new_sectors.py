#!/usr/bin/env python3
"""Round 3, section 16: score the 2026-11-22 predictions against TESS sectors 111 and later.

For the four periodic stars (results/round3/oddeven_summary.csv):

1. MAST, read-only: TESScut sectors and SPOC / TESS-SPOC / QLP light curves with sector >= 111.
2. Every new TESScut sector becomes a light curve on the target's barycentric clock
   (s11_oddeven.tesscut_lightcurve). A sector can be public before it is complete, so the time span
   actually delivered is recorded: compare spans, not just sector numbers, between runs.
3. Predicted events in or near the new data:
   - transits of each star, from P and T0 (the epochs of predictions_2026-11-22.csv, extended);
   - TIC 275647095: the phase-0.8719 dip (P = 17.06402 d, T0 = 2315.5125, 5.9 h box);
   - TIC 107113048: the alias tests at BTJD 4474.96 (P = 74.55 d), 4460.05 (29.82 d) and E43.
   An event is "covered" if its box is >= core.CLEAN_FRAC filled and >= core.CLEAN_EDGE_D from a data
   edge (the round 3 rule, with the fill taken relative to the sector's duty cycle: the S111 FFIs lack
   10 min of every hour); "partial" if any of the box has data; otherwise "not covered".
4. Covered transits: trapezoid fit (s11_oddeven.fit_one) on the TESScut light curve detrended with
   transits masked. O - C against the prediction, in minutes and in sigma (fit and prediction errors
   in quadrature). Depth from SPOC / TESS-SPOC / QLP flux when MAST has it (TESScut depths are diluted).
5. Covered dips and alias tests: mean flux in the box against a straight line through the flanks
   (0.6 to 2.5 box widths either side) of the undetrended light curve. Error: scatter of box-length bin
   means of the sector (core.duration_scale_noise, events masked), over sqrt(fill fraction).

  python round3/s16_new_sectors.py

Outputs: results/round3/s16_sectors.csv, s16_events.csv. Cutouts are cached in work/tesscut/.
"""
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "round2"))
sys.path.insert(0, str(HERE / "round3"))
import st2core as core  # noqa: E402
import st2_pipeline as pl  # noqa: E402
import s11_oddeven as s11  # noqa: E402

warnings.filterwarnings("ignore")
WORK, OUT = HERE / "work", HERE / "results" / "round3"
FIRST_SECTOR = 111
DIP = dict(tic=275647095, P=17.06402, T0=2315.5125, phase=0.8719, box_h=5.9, err_h=2.0, archival_ppm=694)
ALIAS_TESTS = [  # TIC 107113048: label, BTJD, what flat data or a transit there means
    ("P=74.55 d alias", 4474.96, "flat rules out 74.55 d"),
    ("P=29.82 d alias", 4460.05, "flat rules out 29.82 d"),
]


def mast_sectors(tic):
    import lightkurve as lk
    cut = sorted(int(re.search(r"Sector (\d+)", m).group(1)) for m in lk.search_tesscut(f"TIC {tic}").mission)
    sr, prods = pl.lc_products(tic)
    lcs = sorted({(p["sector"], p["author"]) for p in prods if str(sr.target_name[p["idx"]]) == str(tic)})
    return [s for s in cut if s >= FIRST_SECTOR], [x for x in lcs if x[0] >= FIRST_SECTOR], sr, prods


def coverage(t, tc, box_d):
    """(fill fraction of the box, distance to the nearest data edge, status)."""
    if t.size == 0:
        return 0.0, np.nan, "not covered"
    _, frac, _ = core.box_stats(t, np.ones_like(t), np.array([tc]), box_d)
    edges = core.gap_edges(t)
    edge = float(core.edge_distance(edges, tc)[0])
    inside = t.min() <= tc <= t.max()
    # The S111 FFIs lack 3 of every 18 cadences (10 min each hour), so an unbroken box is only ~82%
    # filled. Judge the fill against the data's own duty cycle between gaps > 0.5 d.
    span = np.sum(edges[1::2] - edges[0::2])
    duty = min(1.0, float(np.sum(core.local_cadence(np.sort(t))) / span)) if span > 0 else 1.0
    if frac[0] / duty >= core.CLEAN_FRAC and inside and edge >= core.CLEAN_EDGE_D:
        return float(frac[0]), edge, "covered"
    return float(frac[0]), edge, "partial" if frac[0] > 0 else "not covered"


def box_depth(t, f, tc, box_d, mask_centres=(), mask_d=0.0):
    """Depth of a box at tc against a line through its flanks; error from box-length bin scatter."""
    x = t - tc
    inn = np.abs(x) < box_d / 2
    fl = (np.abs(x) > 0.6 * box_d) & (np.abs(x) < 2.5 * box_d)
    for c in mask_centres:  # keep transits out of the flanks
        fl &= np.abs(t - c) > mask_d
    if inn.sum() < 5 or (fl & (x < 0)).sum() < 5 or (fl & (x > 0)).sum() < 5:
        return np.nan, np.nan
    line = np.polyval(np.polyfit(x[fl], f[fl], 1), x)
    depth = 1 - np.mean(f[inn] / line[inn])
    keep = ~inn
    for c in mask_centres:
        keep &= np.abs(t - c) > mask_d
    from wotan import flatten
    flat = flatten(t[keep], f[keep], method="biweight", window_length=max(4 * box_d, 1.0), edge_cutoff=0.0,
                   break_tolerance=0.5)
    ok = np.isfinite(flat)
    sig = core.duration_scale_noise(t[keep][ok], flat[ok], box_d)
    _, frac, _ = core.box_stats(t, f, np.array([tc]), box_d)
    return float(depth), float(sig / np.sqrt(max(frac[0], 1e-3)))


def retire_cached_cutouts():
    """A public sector can still be growing, and tesscut_phot.cutout reuses any cached file. Rename the
    cached cutouts of the new sectors (suffix .old, one generation kept) so each run downloads afresh."""
    for p in (WORK / "tesscut").glob("**/tess-s*_astrocut.fits"):
        if int(re.search(r"tess-s(\d{4})-", p.name).group(1)) >= FIRST_SECTOR:
            p.replace(p.with_name(p.name + ".old"))


def main():
    retire_cached_cutouts()
    eph = pd.read_csv(OUT / "oddeven_summary.csv").set_index("tic")
    cov = pd.read_csv(WORK / "coverage.csv").set_index("tic")
    sec_rows, ev_rows = [], []
    for tic, e in eph.iterrows():
        ra, dec = cov.loc[tic, "ra"], cov.loc[tic, "dec"]
        cut, lcs, sr, prods = mast_sectors(tic)
        print(f"TIC {tic}: TESScut >= {FIRST_SECTOR}: {cut}; light curves: {lcs}", flush=True)
        for s, a in lcs:
            sec_rows.append(dict(tic=tic, sector=s, source=a, tmin=np.nan, tmax=np.nan, n=np.nan,
                                 noise_box_ppm=np.nan))
        if not cut:
            sec_rows.append(dict(tic=tic, sector=-1, source="none", tmin=np.nan, tmax=np.nan, n=0,
                                 noise_box_ppm=np.nan))
            continue
        dur_d, depth = e.t14_h / 24, e.depth_ppm * 1e-6
        segs = []
        for s in cut:
            t, f = s11.tesscut_lightcurve(tic, ra, dec, s)
            segs.append((s, "TESScut", t, f))
            td, fd = pl.detrend(t, f, dur_d) if t.size > 50 else (t, f)
            sec_rows.append(dict(tic=tic, sector=s, source="TESScut", tmin=t.min(), tmax=t.max(), n=t.size,
                                 noise_box_ppm=core.duration_scale_noise(td, fd, DIP["box_h"] / 24) * 1e6))
            print(f"  S{s} TESScut: {t.size} points, BTJD {t.min():.3f}-{t.max():.3f}", flush=True)
        tall = np.concatenate([g[2] for g in segs])
        fall = np.concatenate([g[3] for g in segs])
        o = np.argsort(tall)
        tall, fall = tall[o], fall[o]
        lo, hi = tall.min() - 3, tall.max() + 3  # list events up to 3 d outside the data

        # depth light curves (SPOC, TESS-SPOC or QLP), where MAST has them for the new sectors
        best = {s: r for s, r in pl.best_per_sector(prods).items() if s >= FIRST_SECTOR}
        psegs = []
        for s, row in sorted(best.items()):
            try:
                tp_, fp_ = pl.load_sector_lc(sr, row, WORK / "lc_cache")
                psegs.append((s, row["author"], tp_, fp_))
            except Exception as ex:
                print(f"  S{s} {row['author']}: {ex}")

        # transits
        ks = np.arange(int(np.ceil((lo - e.T0_btjd) / e.P_d)), int(np.floor((hi - e.T0_btjd) / e.P_d)) + 1)
        tcs = e.T0_btjd + ks * e.P_d
        det = s11.detrend_masked(segs, dur_d, e.P_d, e.T0_btjd) if len(ks) else None
        pdet = s11.detrend_masked(psegs, dur_d, e.P_d, e.T0_btjd) if psegs and len(ks) else None
        for k, tc in zip(ks, tcs):
            perr = np.hypot(e.T0_err_d, k * e.P_err_d)
            frac, edge, status = coverage(tall, tc, dur_d)
            row = dict(tic=tic, kind="transit", label=f"E{k}", t_pred=tc, pred_err_min=perr * 1440,
                       box_h=e.t14_h, coverage=frac, edge_d=edge, status=status)
            if status == "covered":
                r = s11.fit_one(det[0], det[1], det[2], tc, dur_d, depth)
                tot = np.hypot(r["tc_err"], perr)
                elo, ehi = pl.EVENT_TIME_ERR_MIN
                row.update(tc=r["tc"], tc_err_min=r["tc_err"] * 1440, oc_min=(r["tc"] - tc) * 1440,
                           oc_sigma=(r["tc"] - tc) / tot, off_3sigma=abs(r["tc"] - tc) > 3 * tot,
                           degenerate=not (elo <= r["tc_err"] * 1440 <= ehi),
                           depth_tesscut_ppm=r["depth"] * 1e6, depth_tesscut_err_ppm=r["depth_err"] * 1e6)
                if pdet is not None and coverage(pdet[0], tc, dur_d)[2] == "covered":
                    rp = s11.fit_one(pdet[0], pdet[1], pdet[2], tc, dur_d, depth)
                    row.update(depth_ppm=rp["depth"] * 1e6, depth_err_ppm=rp["depth_err"] * 1e6,
                               depth_source=pd.Series(pdet[3][np.abs(pdet[0] - tc) < dur_d]).mode().iloc[0])
            ev_rows.append(row)

        # box tests: the 275647095 dip, the 107113048 alias epochs
        boxes = []
        if tic == DIP["tic"]:
            n = np.arange(int(np.ceil((lo - DIP["T0"]) / DIP["P"] - DIP["phase"])),
                          int(np.floor((hi - DIP["T0"]) / DIP["P"] - DIP["phase"])) + 1)
            boxes += [("dip", f"E{k}+{DIP['phase']}", DIP["T0"] + (k + DIP["phase"]) * DIP["P"], DIP["box_h"],
                       DIP["err_h"] * 60) for k in n]
        if tic == 107113048:
            boxes += [("alias test", lab, tc, e.t14_h, np.nan) for lab, tc, _ in ALIAS_TESTS if lo <= tc <= hi]
        for kind, lab, tc, box_h, perr_min in boxes:
            frac, edge, status = coverage(tall, tc, box_h / 24)
            row = dict(tic=tic, kind=kind, label=lab, t_pred=tc, pred_err_min=perr_min, box_h=box_h,
                       coverage=frac, edge_d=edge, status=status)
            if status == "covered":
                d, err = box_depth(tall, fall, tc, box_h / 24, tcs, 0.75 * dur_d)
                row.update(depth_tesscut_ppm=d * 1e6, depth_tesscut_err_ppm=err * 1e6)
                for s, a, tp_, fp_ in psegs:
                    if coverage(tp_, tc, box_h / 24)[2] == "covered":
                        d, err = box_depth(tp_, fp_, tc, box_h / 24, tcs, 0.75 * dur_d)
                        row.update(depth_ppm=d * 1e6, depth_err_ppm=err * 1e6, depth_source=a)
            ev_rows.append(row)

    secs = pd.DataFrame(sec_rows)
    evs = pd.DataFrame(ev_rows)
    secs.to_csv(OUT / "s16_sectors.csv", index=False, float_format="%.5f")
    evs.to_csv(OUT / "s16_events.csv", index=False, float_format="%.5f")
    print(secs.to_string(index=False))
    print(evs.to_string(index=False) if len(evs) else "no predicted event within 3 d of the new data")
    dips = evs[(evs.get("kind") == "dip") & (evs.get("status") == "covered")] if len(evs) else evs
    if len(dips):
        col = "depth_ppm" if "depth_ppm" in dips and dips["depth_ppm"].notna().all() else "depth_tesscut_ppm"
        d, s = dips[col].to_numpy(), dips[col.replace("_ppm", "_err_ppm")].to_numpy()
        w = 1 / s ** 2
        print(f"dip, {len(d)} orbits ({col}): {np.sum(w * d) / w.sum():.0f} +- {w.sum() ** -0.5:.0f} ppm; "
              f"archival {DIP['archival_ppm']} ppm")


if __name__ == "__main__":
    main()
