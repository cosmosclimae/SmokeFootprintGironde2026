# wbgt_smoke_2026 — récupération des données

Brique 1/5 du pipeline (plan v2). Récupère les entrées WBGT (ERA5-Land-T) et
qualité de l'air (CAMS analyse O3/PM2.5/PM10 + forecast pm10_wildfires) sur la
boîte SO France et la fenêtre 20 juil → 5 août 2026.

## Arborescence
```
config/config.yaml                     # domaine, dates, variables, seuils
workflow/Snakefile                     # règles de download
workflow/scripts/download_era5land.py  # CDS
workflow/scripts/download_cams_analysis.py  # ADS (analyse)
workflow/scripts/download_cams_wildfire.py  # ADS (forecast, traceur feu)
data/raw/…                             # sorties
```

## Une seule clé, deux URLs (important)
Depuis la migration ECMWF, un seul compte / token vaut pour CDS **et** ADS.
Seule l'**URL** change selon le store — d'où le conflit classique quand
`~/.cdsapirc` ne contient qu'une URL. Ici on force l'URL par service (config
`urls:`) et on résout la clé une fois.

- **Clé** : export `CDSAPI_KEY=<ton_token>`, ou laisse-la en `key:` dans
  `~/.cdsapirc` (les scripts la relisent). Peu importe l'`url:` du `.cdsapirc` :
  elle est écrasée par service.
- **URLs** (déjà dans `config/config.yaml`) : CDS pour ERA5-Land, ADS pour CAMS.
- **Accepter les licences** des datasets une fois, sur **chaque** portail
  (CDS et ADS), sinon la requête est refusée.

## Dépendances
```
pip install "snakemake>=8" cdsapi
```

## Lancer
```
# depuis la racine du projet
snakemake -c1                      # tout
snakemake -c1 download_cams_analysis   # une seule cible
```

## Deux points à vérifier au premier run (déjà commentés dans le code)
1. **ERA5-Land juillet 2026** : si "not available", le consolidé traîne 2-3 mois
   → basculer `era5land.dataset` vers l'entrée **ERA5-Land-T** du catalogue CDS.
2. **Convention analyse CAMS** : `type=analysis` + `time` horaire + `leadtime_hour=["0"]`.
   Si retour vide, tester `leadtime_hour=["0".."23"]` + `time=["00:00"]`
   (coller la requête exacte du "Show API request" de l'ADS).

## Reproductibilité (données NRT !)
Les produits NRT (CAMS analyse, ERA5-Land-T) sont écrasés par les versions
consolidées plus tard → **archiver les fichiers `data/raw/` téléchargés**
(Zenodo) avec la date d'accès. Sinon la v1 devient irreproductible.

## Suite
- Brique 2 : `compute_wbgt.py` — Stull 2011 (Tw) + Hajizadeh 2017 (globe),
  **WBGT ombre ET plein soleil** (bracket ; le rayonnement ERA5-Land ne résout
  pas l'atténuation par la fumée). Déaccumuler `ssrd` en W/m² ici.
- Brique 3 : régrillage CAMS+ERA5 sur grille commune + masque terre/mer, masques
  d'aléa actifs par heure.
- Brique 4 : empreinte + facteur A (grille de seuils → bande de sensibilité).
- Brique 5 : carte L(x,t) (ensemble actif de contraintes) + figures.
