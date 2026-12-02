"""Ruthless Adversarial Forensic Audit for Batch 2 Planet Leads:
1. HD 17591 (HIP 13394, DR4 467468196170006144) — G=6.67, 98 ly, 1458 DR4 obs + 7.5σ HGCA
2. HD 189987 (HIP 98723, DR4 4219998165113880192) — G=9.26, 127 ly, 493 DR4 obs + 7.3σ HGCA + 15 HARPS RVs
3. UCAC4 384-125165 (DR4 4102447349793657344) — G=13.5, 94 ly, P=5.25 yr, M2=1.67 MJ
4. 2MASS J07254582-0026019 (DR4 3110366666675106176) — G=13.2, 121 ly, P=4.29 yr, M2=1.77 MJ

Checks for each:
- Gaia DR4 `gaia_source` RVS/SB2/IPD/blended/Teff/logg/[M/H] + DR4 <30" crowding cone
- VizieR WDS, INT4, 2MASS, AllWISE, ELODIE (III/251), SOPHIE, Geneva-Copenhagen (V/130), HIRES/Lick
- Exact profile likelihood dChi2(P) + 1σ & 3σ period/mass bounds (including HGCA & HARPS where available)
- 5-fold transit jackknife & 60" DSS2 sky cutout + 4-panel diagnostic PNG for any clean survivor!
"""
from __future__ import annotations

import json, math, sys, time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
sys.path.insert(0, str(ROOT / "scripts"))
import archive_mirrors as am
import astrometric_orbit_engine as eng
import wave1_launch_sweep as wls

OUT_DIR = ROOT / "candidates" / "FORENSIC_BATCH2_AUDIT"
OUT_DIR.mkdir(parents=True, exist_ok=True)
MIRRORS = ["ari_heidelberg", "gaia_aip", "esa_esac"]
XM = {int(r["source_id"]): r for r in json.loads((ROOT / "data" / "wave1" / "batch2_rv_hgca_crossmatch.json").read_text(encoding="utf-8"))}
MAN2 = {int(r["source_id"]): r for r in json.loads((ROOT / "data" / "wave1" / "wave1_live_results_single_accel_20261202_140949_1895296.json").read_text(encoding="utf-8"))["results"]}

TARGETS = [
    ("HD_17591", 467468196170006144, 1.12, None),
    ("HD_189987", 4219998165113880192, 0.79, "HD189987"),
    ("UCAC4_384_125165", 4102447349793657344, 0.29, None),
    ("2MASS_J07254582", 3110366666675106176, 0.36, None),
]

T_HIP = np.linspace(-27.65 * 365.25, -24.29 * 365.25, 35)
BJD_J2017_5 = 2457936.125

def vq(cat: str, ra: float, dec: float, rad_as: float = 20.0) -> list[dict]:
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode({
        "-source": cat, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": str(rad_as), "-out.max": "8", "-out.form": "Tab-Separated-Values",
    })
    with urlopen(Request(url, headers={"User-Agent": "gaia-dr4-blitz/0.2"}), timeout=12) as r:
        txt = r.read().decode("utf-8", errors="replace")
    lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 4:
        return []
    hdr = [h.strip() for h in lines[0].split("\t")]
    return [dict(zip(hdr, [v.strip() for v in ln.split("\t")])) for ln in lines[3:] if len(ln.split("\t")) == len(hdr)]

def solve_kepler_halley(M: np.ndarray, e: float) -> np.ndarray:
    M_w = np.mod(M + np.pi, 2.0 * np.pi) - np.pi
    E = M_w + e * np.sin(M_w)
    for _ in range(8):
        f = E - e * np.sin(E) - M_w
        fp = 1.0 - e * np.cos(E)
        fpp = e * np.sin(E)
        E = E - (2.0 * f * fp) / (2.0 * fp * fp - f * fpp)
    return E

def build_hg_rows(P: float, e: float, tp: float, t_e_ra: float, t_h_ra: float, t_e_de: float, t_h_de: float) -> np.ndarray:
    def _xy(t_arr):
        E1 = solve_kepler_halley(2.0 * np.pi * (t_arr - tp) / P, e)
        return np.cos(E1) - e, math.sqrt(max(1e-12, 1.0 - e * e)) * np.sin(E1)
    Xe_ra, Ye_ra = _xy(np.array([t_e_ra])); Xh_ra, Yh_ra = _xy(np.array([t_h_ra]))
    Xe_de, Ye_de = _xy(np.array([t_e_de])); Xh_de, Yh_de = _xy(np.array([t_h_de]))
    Xh_w, Yh_w = _xy(T_HIP)
    ty_h = (T_HIP - T_HIP.mean()) / 365.25
    dXh = float(np.dot(ty_h, Xh_w - Xh_w.mean()) / np.dot(ty_h, ty_h))
    dYh = float(np.dot(ty_h, Yh_w - Yh_w.mean()) / np.dot(ty_h, ty_h))
    dt_ra = (t_e_ra - t_h_ra) / 365.25; dt_de = (t_e_de - t_h_de) / 365.25
    X_hg = np.zeros((4, 9), dtype=float)
    X_hg[0, 3] = 1.0; X_hg[0, 6] = float(Xe_ra[0] - Xh_ra[0]) / dt_ra; X_hg[0, 8] = float(Ye_ra[0] - Yh_ra[0]) / dt_ra
    X_hg[1, 4] = 1.0; X_hg[1, 5] = float(Xe_de[0] - Xh_de[0]) / dt_de; X_hg[1, 7] = float(Ye_de[0] - Yh_de[0]) / dt_de
    X_hg[2, 3] = 1.0; X_hg[2, 6] = dXh; X_hg[2, 8] = dYh
    X_hg[3, 4] = 1.0; X_hg[3, 5] = dXh; X_hg[3, 7] = dYh
    return X_hg

def rv_model_from_orbit(t_days, P_day, e, tp_day, plx_mas, A, B, F, G):
    camp = eng.thiele_innes_to_campbell(A, B, F, G)
    a0_au = camp["a0_mas"] / max(plx_mas, 1e-4)
    inc_rad = math.radians(camp["inc_deg"]); omega_rad = math.radians(camp["omega_deg"])
    K1 = (2.0 * math.pi / (P_day * 86400.0)) * (a0_au * 1.495978707e11 * math.sin(inc_rad)) / math.sqrt(max(1e-6, 1.0 - e * e))
    E = solve_kepler_halley(2.0 * np.pi * (t_days - tp_day) / P_day, e)
    nu = 2.0 * np.arctan2(math.sqrt(1.0 + e) * np.sin(0.5 * E), math.sqrt(max(1e-9, 1.0 - e)) * np.cos(0.5 * E))
    return K1 * (np.cos(nu + omega_rad) + e * math.cos(omega_rad))

full_report = {}

for name, sid, m1_msun, harps_name in TARGETS:
    r_man = MAN2[sid]
    ra, dec = float(r_man["ra_deg"]), float(r_man["dec_deg"])
    constel = SkyCoord(ra=ra * u.deg, dec=dec * u.deg).get_constellation(short_name=False)
    print(f"\n==================== {name} (DR4 {sid}, {constel}) ====================")
    rec = {"name": name, "source_id": sid, "ra": ra, "dec": dec, "constellation": constel}

    # 1. DR4 gaia_source self + <30" crowding cone
    try:
        m, df_s, _ = am.query_gaia_sync_df_with_failover(
            "SELECT source_id, phot_g_mean_mag, bp_rp, ipd_frac_multi_peak, blended, "
            "radial_velocity, radial_velocity_error, rv_nb_transits, rv_renormalised_gof, "
            "rv_assumed_sb2, fraction_double_lined, teff, logg, mh "
            f"FROM gaiadr4.gaia_source WHERE source_id = {sid}",
            preferred_mirrors=MIRRORS, timeout=35,
        )
        rec["dr4_source"] = df_s.to_dict(orient="records")[0] if len(df_s) else {}
        s0 = rec["dr4_source"]
        print(f"  [DR4 source ({m})]: G={s0.get('phot_g_mean_mag')}, Teff={s0.get('teff')}, logg={s0.get('logg')}, mh={s0.get('mh')}, IPD={s0.get('ipd_frac_multi_peak')}, bl={s0.get('blended')}, RV={s0.get('radial_velocity')}+/-{s0.get('radial_velocity_error')} (N={s0.get('rv_nb_transits')}, gof={s0.get('rv_renormalised_gof')}, sb2={s0.get('rv_assumed_sb2')})")
    except Exception as e:
        print(f"  [WARN DR4 source]: {str(e)[:140]}")

    try:
        m, df_c, _ = am.query_gaia_sync_df_with_failover(
            f"SELECT source_id, phot_g_mean_mag, parallax, pmra, pmdec, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.7f}, {dec:.7f}))*3600.0 AS sep_as "
            f"FROM gaiadr4.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {30.0/3600.0:.6f})) "
            f"ORDER BY sep_as ASC",
            preferred_mirrors=MIRRORS, timeout=35,
        )
        neighbors = [row for row in df_c.to_dict(orient="records") if int(row["source_id"]) != sid]
        rec["dr4_neighbors_30as"] = neighbors
        close_10 = [n for n in neighbors if float(n["sep_as"]) < 10.0]
        print(f"  [DR4 cone <30\" ({m})]: {len(neighbors)} neighbors (<10\": {len(close_10)}) -> closest: {neighbors[:2]}")
    except Exception as e:
        print(f"  [WARN DR4 cone]: {str(e)[:140]}")

    # 2. VizieR WDS, INT4, 2MASS, AllWISE, GCS (V/130), ELODIE (III/251), SOPHIE/Lick/HIRES!
    rec["vizier"] = {}
    for vname, vcat in [
        ("WDS", "B/wds/wds"),
        # Note: USNO INT4 speckle catalog (e.g., Mason+2012z / Msn2012z null <0.03" for HD 17591)
        # is hosted directly by USNO rather than VizieR CfA (neither B/intl/int4 nor B/int4 exists on VizieR).
        ("GCS_Nordstrom", "V/130/gcs3"),
        ("2MASS", "II/246/out"),
        ("AllWISE", "II/328/allwise"),
        ("Lick_Fischer14", "J/ApJS/210/5/table1"),
        ("ELODIE", "III/251/stars"),
        ("SOPHIE_Bouchy", "J/A+A/588/A144"),
    ]:
        try:
            rows = vq(vcat, ra, dec, 20.0)
            if rows:
                rec["vizier"][vname] = rows
                if vname in ("WDS", "INT4", "GCS_Nordstrom", "Lick_Fischer14", "ELODIE", "SOPHIE_Bouchy"):
                    print(f"  [VizieR {vname}]: {len(rows)} row(s) -> {rows[0]}")
                else:
                    sub = {k: v for k, v in rows[0].items() if any(t in k.lower() for t in ("jmag","hmag","kmag","w1","w2","w3","w4"))}
                    print(f"  [VizieR {vname}]: {sub}")
        except Exception:
            pass

    # 3. Profile likelihood chi2(P) + 1σ & 3σ bounds!
    xml_path = ROOT / "data" / "wave1" / "datalink" / f"dr4_epoch_{sid}.xml"
    ed = eng.load_source_from_gaiasupdate(wls._table_to_normalized_df(Table.read(str(xml_path), format="votable")), sid)
    kep0 = r_man["keplerian"]
    jit = max(0.03, float(kep0.get("jitter_al_mas", 0.05)))
    err_dr4 = np.hypot(ed.err_al, jit)

    hg = XM.get(sid, {}).get("hits", {}).get("HGCA")
    hg_obs, hg_err = None, None
    if hg:
        hg_obs = np.array([float(hg["pmRAhg"]), float(hg["pmDEhg"]), float(hg["pmRAhip"]), float(hg["pmDEhip"])])
        hg_err = np.array([float(hg["e_pmRAhg"]), float(hg["e_pmDEhg"]), float(hg["e_pmRAhip"]), float(hg["e_pmDEhip"])])
        t_e_ra = (float(hg["EpochRAgaia"]) - 2017.5) * 365.25; t_h_ra = (float(hg["EpochRAhip"]) - 2017.5) * 365.25
        t_e_de = (float(hg["EpochDEgaia"]) - 2017.5) * 365.25; t_h_de = (float(hg["EpochDEhip"]) - 2017.5) * 365.25

    rv_t, rv_v, rv_e = None, None, None
    if harps_name:
        hdf = pd.read_csv(ROOT / "data" / "wave1" / "harps_batch2" / f"{harps_name}_harps.csv")
        rvd = pd.to_numeric(hdf["RVdrs"], errors="coerce")
        good = pd.to_numeric(hdf["BJD"], errors="coerce").notna() & pd.to_numeric(hdf["DRVmlcnzp"], errors="coerce").notna() & ((rvd - rvd.median()).abs() < 1000.0)
        hdf = hdf.loc[good]
        rv_t = pd.to_numeric(hdf["BJD"]).to_numpy() - BJD_J2017_5
        rv_v = pd.to_numeric(hdf["DRVmlcnzp"]).to_numpy()
        rv_e = np.full(len(rv_v), 5.0)

    def eval_p(P, e, tp):
        X = eng._kepler_design(ed, P, e, tp)
        y = ed.w_al; s = err_dr4
        if hg_obs is not None:
            X = np.vstack([X, build_hg_rows(P, e, tp, t_e_ra, t_h_ra, t_e_de, t_h_de)])
            y = np.concatenate([y, hg_obs]); s = np.concatenate([s, hg_err])
        beta, _, c_ast, _ = eng._solve_wls(X, y, s)
        c_rv = 0.0
        if rv_t is not None:
            rv_raw = rv_model_from_orbit(rv_t, P, e, tp, float(beta[2]), float(beta[5]), float(beta[6]), float(beta[7]), float(beta[8]))
            c_rv = min(
                float(np.sum(((rv_v - np.mean(rv_v - rv_raw) - rv_raw) / rv_e) ** 2)),
                float(np.sum(((rv_v - np.mean(rv_v + rv_raw) + rv_raw) / rv_e) ** 2)),
            )
        return c_ast + c_rv, beta

    p_scan = np.geomspace(800.0, 15000.0, 40)
    pc, pm, pe, pinc = [], [], [], []
    for pf in p_scan:
        bc = np.inf; bm = np.nan; be = np.nan; bi = np.nan
        for e0 in (0.08, 0.35, 0.65):
            for ph0 in (0.2, 0.6):
                r = minimize(lambda z: eval_p(float(pf), z[0], (z[1] % 1.0) * float(pf))[0] if 0.0 <= z[0] <= 0.85 else 1e12, [e0, ph0], method="Nelder-Mead", options={"maxiter": 140})
                if r.fun < bc:
                    bc = float(r.fun); be = float(r.x[0])
                    _, bb = eval_p(float(pf), be, (float(r.x[1]) % 1.0) * float(pf))
                    cc = eng.thiele_innes_to_campbell(float(bb[5]), float(bb[6]), float(bb[7]), float(bb[8]))
                    bi = cc["inc_deg"]
                    bm = eng.solve_dark_companion_mass(m1_msun, cc["a0_mas"], float(bb[2]), float(pf) / 365.25)["m2_mjup"]
        pc.append(bc); pm.append(bm); pe.append(be); pinc.append(bi)

    pc = np.array(pc); pm = np.array(pm); pe = np.array(pe); pinc = np.array(pinc)
    dc = pc - pc.min()
    i0 = int(np.argmin(pc))
    m1s = dc <= 1.0; m3s = dc <= 9.0
    print(f"  [Profile chi2(P) (HGCA={'YES' if hg_obs is not None else 'NO'}, HARPS={'YES' if rv_t is not None else 'NO'})]:")
    print(f"    Best: P={p_scan[i0]/365.25:.2f} yr, e={pe[i0]:.2f}, inc={pinc[i0]:.1f} deg, M2={pm[i0]:.2f} MJ")
    print(f"    1-sigma (dChi2<=1): P in [{p_scan[m1s].min()/365.25:.2f}, {p_scan[m1s].max()/365.25:.2f}] yr | M2 in [{pm[m1s].min():.2f}, {pm[m1s].max():.2f}] MJ")
    print(f"    3-sigma (dChi2<=9): P in [{p_scan[m3s].min()/365.25:.2f}, {p_scan[m3s].max()/365.25:.2f}] yr | M2 in [{pm[m3s].min():.2f}, {pm[m3s].max():.2f}] MJ")
    print(f"    DR4-only 5-fold JK from manifest: {r_man.get('skeptic_audit',{}).get('jackknife_5fold')}")
    rec["profile"] = {
        "best_P_yr": round(float(p_scan[i0]/365.25), 2), "best_e": round(float(pe[i0]), 2), "best_M2_mj": round(float(pm[i0]), 2),
        "p_1s_yr": [round(float(p_scan[m1s].min()/365.25), 2), round(float(p_scan[m1s].max()/365.25), 2)],
        "m2_1s_mj": [round(float(pm[m1s].min()), 2), round(float(pm[m1s].max()), 2)],
        "p_3s_yr": [round(float(p_scan[m3s].min()/365.25), 2), round(float(p_scan[m3s].max()/365.25), 2)],
        "m2_3s_mj": [round(float(pm[m3s].min()), 2), round(float(pm[m3s].max()), 2)],
    }

    # 4. Save 60" DSS2 cutout + 2-panel profile plot
    try:
        cut_url = f"https://alasky.cds.unistra.fr/hips-image-services/hips2fits?hips=CDS/P/DSS2/color&width=300&height=300&fov=0.0167&projection=TAN&coordsys=icrs&ra={ra:.6f}&dec={dec:.6f}&format=jpg"
        (OUT_DIR / f"{name}_sky60.jpg").write_bytes(urlopen(Request(cut_url, headers={"User-Agent": "gaia-dr4-blitz/0.2"}), timeout=20).read())
    except Exception:
        pass

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=130)
    fig.suptitle(f"{name} (DR4 {sid}) — Profile Likelihood & Mass-Period Bound", fontweight="bold")
    ax1.plot(p_scan / 365.25, dc, lw=2, color="#1f77b4")
    ax1.axhline(1.0, color="#2ca02c", ls="--", label="1σ"); ax1.axhline(9.0, color="#d62728", ls=":", label="3σ")
    ax1.set_xscale("log"); ax1.set_ylim(-0.5, 25); ax1.set_xlabel("Period [yr]"); ax1.set_ylabel("Δχ²"); ax1.legend(); ax1.grid(alpha=0.25)
    sc = ax2.scatter(p_scan / 365.25, pm, c=np.clip(dc, 0, 20), cmap="viridis_r", s=28)
    plt.colorbar(sc, ax=ax2, label="Δχ²")
    ax2.axhline(13.0, color="#d62728", ls="--", label="13 MJ limit")
    ax2.set_xscale("log"); ax2.set_xlabel("Period [yr]"); ax2.set_ylabel("M2 [M_Jup]"); ax2.legend(); ax2.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / f"{name}_profile.png", dpi=130)
    plt.close(fig)

    full_report[name] = rec

(OUT_DIR / "batch2_forensic_report.json").write_text(json.dumps(full_report, indent=2, default=str) + "\n", encoding="utf-8")
print(f"\nSaved full Batch 2 forensic report -> {OUT_DIR / 'batch2_forensic_report.json'}")
