"""Validation station ↔ maille — PM2.5 Atmo vs CAMS analyse.

Gère plusieurs formats AASQA (Occitanie, Nouvelle-Aquitaine…) : séparateur,
noms de colonnes de coords, nommage polluant et format de date auto-détectés.
Filtre : PM2.5, métrique HORAIRE, influence FOND.

Métriques par station : biais, RMSE, corrélation, ratio des pics (station/CAMS)
= chiffre la sous-estimation de la maille 10 km vs mesure ponctuelle.

Entrées : aligned.nc (pm2p5_conc) + 1..n CSV Atmo
Sorties  : validation.csv + validation_scatter.png + validation_contingency.csv
"""
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pyproj import Transformer

_TR = Transformer.from_crs("EPSG:2154", "EPSG:4326", always_xy=True)   # Lambert93 -> WGS84
CONT_THR = [15.0, 25.0, 35.5, 55.5, 125.5]   # seuils PM2.5 pour la contingence


def contingency(o, c, thr):
    """Table de contingence station↔maille au seuil thr (sur paires horaires poolées).
    H hit, M miss, FA fausse alerte ; POD=H/(H+M), FAR=FA/(H+FA), CSI=H/(H+M+FA)."""
    ob, cb = o >= thr, c >= thr
    H = int((ob & cb).sum()); M = int((ob & ~cb).sum()); FA = int((~ob & cb).sum())
    pod = H / (H + M) if (H + M) else np.nan
    far = FA / (H + FA) if (H + FA) else np.nan
    csi = H / (H + M + FA) if (H + M + FA) else np.nan
    bias = (H + FA) / (H + M) if (H + M) else np.nan     # biais de fréquence (<1 = maille sous-détecte)
    return dict(seuil=thr, obs_depass=H + M, H=H, M=M, FA=FA,
                POD=round(pod, 2), FAR=round(far, 2), CSI=round(csi, 2), biais_freq=round(bias, 2))


def roc_youden(obs_pos, cams, grid):
    """ROC seuil-maille : renvoie fpr[], tpr[], AUC, seuil optimal (Youden), J."""
    P = int(obs_pos.sum()); N = int((~obs_pos).sum())
    tpr = np.array([(cams >= th)[obs_pos].sum() / P if P else np.nan for th in grid])
    fpr = np.array([(cams >= th)[~obs_pos].sum() / N if N else np.nan for th in grid])
    order = np.argsort(fpr)
    fs, ts = fpr[order], tpr[order]
    auc = float(np.sum(np.diff(fs) * (ts[1:] + ts[:-1]) / 2.0))   # trapèze (indép. version numpy)
    J = tpr - fpr
    k = int(np.nanargmax(J))
    return fpr, tpr, auc, float(grid[k]), float(J[k])


def read_atmo(path):
    """Lit un CSV AASQA quel que soit son format ; renvoie PM2.5 horaire fond."""
    with open(path, encoding="utf-8-sig") as f:
        head = f.readline()
    sep = ";" if head.count(";") >= head.count(",") else ","
    d = pd.read_csv(path, sep=sep, encoding="utf-8-sig")
    d.columns = [c.strip().lstrip("\ufeff") for c in d.columns]
    xc = "x_l93" if "x_l93" in d.columns else "x_reglementaire"
    yc = "y_l93" if "y_l93" in d.columns else "y_reglementaire"
    d = d[d["nom_poll"].astype(str).str.contains(r"2[.,]5", regex=True, na=False)]   # PM2.5
    d = d[d["metrique"].astype(str).str.contains("horaire", case=False, na=False)]     # horaire
    d = d[d["influence"].astype(str).str.strip().eq("Fond")]                           # fond
    d = d[d["valeur"].notna()]
    if len(d) == 0:
        return None
    # dates : deux formats. NA = ISO+fuseau (UTC sûr). Occitanie = US AM/PM,
    # fuseau NON indiqué -> supposé UTC. ⚠️ À VÉRIFIER : si les timestamps
    # Occitanie sont en heure locale (CEST=UTC+2), soustraire 2 h avant compa
    # CAMS (symptôme : r bas ou pic diurne décalé de 2 h).
    s0 = str(d["date_debut"].iloc[0])
    if "AM" in s0 or "PM" in s0:
        t = pd.to_datetime(d["date_debut"], format="%m/%d/%Y %I:%M:%S %p", errors="coerce")
    else:
        t = pd.to_datetime(d["date_debut"], utc=True, errors="coerce").dt.tz_localize(None)
    # DataFrame propre (évite la collision quand le CSV a DÉJÀ des colonnes x/y)
    out = pd.DataFrame({
        "nom_station": d["nom_station"].to_numpy(),
        "x": pd.to_numeric(d[xc], errors="coerce").to_numpy(),
        "y": pd.to_numeric(d[yc], errors="coerce").to_numpy(),
        "valeur": pd.to_numeric(d["valeur"], errors="coerce").to_numpy(),
        "t": np.asarray(t),
    })
    return out.dropna(subset=["t", "x", "y", "valeur"])


def main():
    al = xr.open_dataset(snakemake.input.aligned)                 # noqa: F821
    paths = snakemake.input.stations                              # noqa: F821
    if isinstance(paths, str):
        paths = [paths]
    parts = []
    for x in paths:
        p = read_atmo(x)
        n = 0 if p is None else p["nom_station"].nunique()
        print(f"  {x.split('/')[-1]} : {n} stations PM2.5 horaire fond"
              + ("  ⚠️ AUCUNE (mauvais polluant/fréquence ?)" if n == 0 else ""))
        if p is not None:
            parts.append(p)
    if not parts:
        raise ValueError("Aucun PM2.5 horaire de fond trouvé (vérifie que les exports "
                         "sont bien PM2.5 + horaire).")
    df = pd.concat(parts, ignore_index=True).drop_duplicates()
    lon, lat = _TR.transform(df["x"].values, df["y"].values)
    df["lon"], df["lat"] = lon, lat

    lo0, lo1 = float(al.longitude.min()), float(al.longitude.max())
    la0, la1 = float(al.latitude.min()), float(al.latitude.max())

    rows, po, pc, pairs = [], [], [], {}
    for st, g in df.groupby("nom_station"):
        la, lo = float(g["lat"].iloc[0]), float(g["lon"].iloc[0])
        if not (lo0 <= lo <= lo1 and la0 <= la <= la1):
            continue
        cell = al["pm2p5_conc"].sel(latitude=la, longitude=lo, method="nearest")
        if not np.isfinite(cell.values).any():
            continue
        j = pd.concat([g.set_index("t")["valeur"].sort_index().rename("obs"),
                       cell.to_series().rename("cams")], axis=1).dropna()
        if len(j) < 24:
            continue
        rows.append(dict(station=st, n=len(j), obs_max=round(j.obs.max(), 1),
                         cams_max=round(j.cams.max(), 1), biais=round((j.cams - j.obs).mean(), 1),
                         rmse=round(float(np.sqrt(((j.cams - j.obs) ** 2).mean())), 1),
                         r=round(j.obs.corr(j.cams), 2),
                         ratio_pic=round(j.obs.max() / j.cams.max(), 2) if j.cams.max() > 0 else np.nan))
        po += list(j.obs.values); pc += list(j.cams.values)
        pairs[st] = (j.obs.values, j.cams.values)

    res = pd.DataFrame(rows).sort_values("station")
    res.to_csv(snakemake.output.csv, index=False)                 # noqa: F821

    o, c = np.array(po), np.array(pc)
    fig, ax = plt.subplots(figsize=(5.2, 5.2), constrained_layout=True)
    ax.scatter(c, o, s=4, alpha=.15, color="#2171b5")
    m = max(o.max(), c.max()) * 1.05
    ax.plot([0, m], [0, m], "k--", lw=1, label="1:1")
    ax.set_xlabel("CAMS maille PM2.5 (µg/m³)"); ax.set_ylabel("station PM2.5 (µg/m³)")
    ax.set_xlim(0, m); ax.set_ylim(0, m)
    ax.set_title(f"Validation station ↔ maille CAMS\nr={np.corrcoef(o, c)[0,1]:.2f}  "
                 f"biais méd={res.biais.median():.1f}  ratio pic méd={res.ratio_pic.median():.2f}", fontsize=9)
    ax.legend(fontsize=8)
    fig.savefig(snakemake.output.scatter, dpi=150)                # noqa: F821

    # --- contingence POD/FAR/CSI par seuil (sur paires horaires poolées) ---
    cont = pd.DataFrame([contingency(o, c, thr) for thr in CONT_THR
                         if int((o >= thr).sum()) >= 10])          # au moins 10 dépassements obs
    cont.to_csv(snakemake.output.contingency, index=False)        # noqa: F821

    print(res.to_string(index=False))
    print(f"\nstations : {len(res)} | biais médian (CAMS-station) : {res.biais.median():.1f} µg/m³ "
          f"(négatif = CAMS sous-estime)")
    print(f"RMSE médian : {res.rmse.median():.1f} | r médian : {res.r.median():.2f} "
          f"| ratio pic médian station/CAMS : {res.ratio_pic.median():.2f}")
    print("\ncontingence station↔maille (dépassements) :")
    print(cont.to_string(index=False))
    print("POD chute quand le seuil monte = la maille rate les dépassements sévères.")

    # === Calage seuil-maille par ROC/Youden, validation LOO (perspective, cf. Defrance 2014) ===
    TARGET = 25.0
    GRID = np.arange(0.0, 100.5, 0.5)
    sts = list(pairs.keys())
    theta = []
    tp = fp = fn = tn = 0
    for s in sts:                                            # leave-one-station-out
        o = np.concatenate([pairs[k][0] for k in sts if k != s])
        c = np.concatenate([pairs[k][1] for k in sts if k != s])
        _, _, _, th_opt, _ = roc_youden(o >= TARGET, c, GRID)     # calage sur 29
        theta.append(th_opt)
        os_, cs_ = pairs[s]; osp = os_ >= TARGET; pred = cs_ >= th_opt   # validation sur 1
        tp += int((pred & osp).sum()); fp += int((pred & ~osp).sum())
        fn += int((~pred & osp).sum()); tn += int((~pred & ~osp).sum())
    pod_oos = tp / (tp + fn) if (tp + fn) else np.nan
    far_oos = fp / (tp + fp) if (tp + fp) else np.nan
    allo = np.concatenate([pairs[k][0] for k in sts]); allc = np.concatenate([pairs[k][1] for k in sts])
    fpr, tpr, auc, th_all, _ = roc_youden(allo >= TARGET, allc, GRID)
    roc = pd.DataFrame([dict(cible_station=TARGET, seuil_maille_opt_median=round(float(np.median(theta)), 1),
                             iqr_bas=round(float(np.percentile(theta, 25)), 1),
                             iqr_haut=round(float(np.percentile(theta, 75)), 1),
                             AUC=round(auc, 3), POD_LOO=round(pod_oos, 2), FAR_LOO=round(far_oos, 2),
                             n_folds=len(sts))])
    roc.to_csv(snakemake.output.roc, index=False)                 # noqa: F821

    figr, axr = plt.subplots(figsize=(4.6, 4.6), constrained_layout=True)
    axr.plot(fpr, tpr, "-", color="#2171b5", lw=1.6, label=f"AUC={auc:.3f}")
    axr.plot([0, 1], [0, 1], "k:", lw=.8)
    ko = int(np.nanargmax(tpr - fpr))
    axr.plot(fpr[ko], tpr[ko], "o", color="crimson", ms=7,
             label=f"Youden @ maille≥{th_all:.1f} µg/m³")
    axr.set_xlabel("taux de fausses alertes (FPR)"); axr.set_ylabel("détection (POD)")
    axr.set_title(f"ROC détection dépassement station≥{TARGET:.0f}\n(seuil-maille CAMS balayé)", fontsize=9)
    axr.legend(fontsize=8, loc="lower right"); axr.set_xlim(0, 1); axr.set_ylim(0, 1)
    figr.savefig(snakemake.output.roc_fig, dpi=150)               # noqa: F821

    print(f"\nLOO-ROC (cible station {TARGET:.0f}) : seuil-maille optimal médian "
          f"{np.median(theta):.1f} µg/m³ [IQR {np.percentile(theta,25):.1f}-{np.percentile(theta,75):.1f}] | "
          f"AUC={auc:.3f} | POD_LOO={pod_oos:.2f} FAR_LOO={far_oos:.2f}")


if __name__ == "__main__":
    main()
