"""Surface brûlée réelle = union des polygones CEMS/EFFIS (dénominateur de A).

Avale 1..n fichiers vecteur (shapefile, GeoJSON, GPKG) de périmètres brûlés
(EFFIS "Burnt Areas" ou CEMS observedEventA). Reprojette en ETRS89-LAEA Europe
(EPSG:3035, équivalent-surface, standard EU), dissout les recouvrements, et
renvoie la surface en km².

Entrée  : liste de fichiers vecteur
Sortie  : burned_area.csv (surface par source + UNION)
"""
import geopandas as gpd
import pandas as pd
from shapely.ops import unary_union

EQ_AREA = "EPSG:3035"   # ETRS89-LAEA Europe : surfaces correctes en Europe


def main():
    paths = snakemake.input.polygons                              # noqa: F821
    if isinstance(paths, str):
        paths = [paths]

    geoms, per_source = [], []
    for p in paths:
        g = gpd.read_file(p)
        if g.crs is None:
            raise ValueError(f"{p}: pas de CRS défini — précise-le avant.")
        g = g.to_crs(EQ_AREA)
        # ne garder que les polygones valides et non vides
        g = g[g.geometry.notna() & ~g.geometry.is_empty]
        g["geometry"] = g.geometry.buffer(0)                      # répare les auto-intersections
        area_km2 = float(g.geometry.area.sum()) / 1e6
        per_source.append((p.split("/")[-1], round(area_km2, 2)))
        geoms.extend(list(g.geometry.values))

    union = unary_union(geoms)                                    # dissout les recouvrements
    union_km2 = float(union.area) / 1e6

    rows = [dict(source=s, km2=a, ha=round(a * 100, 0)) for s, a in per_source]
    rows.append(dict(source="UNION (dénominateur A)", km2=round(union_km2, 2), ha=round(union_km2 * 100, 0)))
    tab = pd.DataFrame(rows)
    tab.to_csv(snakemake.output.csv, index=False)                 # noqa: F821

    print(tab.to_string(index=False))
    somme = sum(a for _, a in per_source)
    if somme > 0:
        print(f"\nrecouvrement entre polygones : {somme - union_km2:.2f} km² "
              f"({100*(somme-union_km2)/somme:.1f}% de la somme brute)")
    print(f"\n-> burned_km2 = {union_km2:.1f}   (à reporter dans config: burned_km2)")


if __name__ == "__main__":
    main()
