#!/usr/bin/env python3
"""Fige les tables de tir publiées par Hornady et Federal, telles que les a relevées le
banc d'essai de ballisticcalculator.com, en une référence versionnée.

    python3 scripts/gen_manufacturer_tables.py CHEMIN/benchmark.csv

À lancer DÉLIBÉRÉMENT, comme gen_ballistics_reference.py : la référence est gelée, et
check_manufacturer_tables.py n'a besoin ni du réseau, ni de ce fichier.

SOURCE. « Ballistic Calculator Accuracy Benchmark », v0.1.0, passage du 14 décembre 2026,
https://ballisticcalculator.com/benchmark, fichier
https://ballisticcalculator.com/data/files/benchmark/benchmark.csv (3 471 lignes),
licence CC BY 4.0. Les valeurs de référence sont celles des fabricants : chaque table
porte l'adresse de la page Hornady ou Federal d'où elle vient, et celle de la page qui
donne ses conditions (atmosphère, hauteur de lunette).

CE QUI EST REPRIS. Les données d'entrée de chaque table (CB et modèle de traînée, masse,
vitesse initiale, distance de zéro, hauteur de lunette, vent, atmosphère) et les valeurs
PUBLIÉES : chute, dérive, vitesse. Ni les valeurs calculées par le solveur du site, ni
ses écarts : on confronte notre solveur aux tables des fabricants, pas au leur. Seules
les lignes « primary » (le CB et le modèle de traînée que la page imprime) sont
gardées ; les lignes « alternate-model » rejouent la même charge avec l'autre modèle.
La bouche et la distance de zéro sont écartées : leur chute est fixée par construction.

CE QUI N'EST PAS VÉRIFIÉ ICI. La conformité de chaque ligne à la page du fabricant :
c'est le travail du banc, ligne par ligne, avec l'adresse de sa source. Les conditions
de Federal ne donnent pas l'humidité : le banc a pris 78 %, comme Hornady.
"""
import csv
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SORTIE = os.path.join(ROOT, "data", "ballistics", "manufacturer_tables.json")

# Empreinte du fichier lu le 2026-12-20. Une autre empreinte veut dire une autre version
# du banc : la relire, puis mettre à jour cette ligne et la provenance ci-dessous.
SHA256_ATTENDU = "3bfe3658d347633681723bdfe4bfed09405faf89a20769989f9a9069fa21f28d"

# Le banc ne donne pas le calibre de la balle. Le solveur n'en a pas besoin pour la
# trajectoire (le facteur de forme SD/CB le fait disparaître de la décélération), mais
# une table sans calibre laisserait croire le contraire.
CALIBRE_PO = {
    "22-250-remington": 0.224, "223-remington": 0.224, "556-nato": 0.224,
    "243-winchester": 0.243, "6mm-creedmoor": 0.243,
    "65-creedmoor": 0.264, "65-prc": 0.264,
    "270-winchester": 0.277,
    "7mm-rem-mag": 0.284, "7mm-prc": 0.284,
    "30-06-springfield": 0.308, "308-winchester": 0.308, "300-win-mag": 0.308,
    "300-prc": 0.308, "300-blackout": 0.308, "30-30-winchester": 0.308,
}


def nombre(texte):
    return None if texte == "" else float(texte)


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__.split("\n\n")[1])
    chemin = sys.argv[1]
    with open(chemin, "rb") as fh:
        empreinte = hashlib.sha256(fh.read()).hexdigest()
    if empreinte != SHA256_ATTENDU:
        sys.exit("Empreinte inattendue (%s) : ce n'est pas le fichier relu le 2026-12-20." % empreinte)

    with open(chemin, encoding="utf-8") as fh:
        lignes = [l for l in csv.DictReader(fh) if l["run"] == "primary"]

    tables = {}
    for l in lignes:
        cle = (l["ref_id"], l["table"])
        t = tables.get(cle)
        if t is None:
            t = tables[cle] = {
                "id": "%s|%s" % cle,
                "fabricant": l["maker"],
                "produit": l["product"],
                "cartouche": l["cartridge_slug"],
                "table": l["table"],
                "modele": l["drag_model"],
                "cb": float(l["ballistic_coefficient"]),
                "masse_gr": float(l["bullet_weight_gr"]),
                "calibre_po": CALIBRE_PO[l["cartridge_slug"]],
                "v0_fps": float(l["muzzle_velocity_fps"]),
                "zero_yd": float(l["zero_range_yd"]),
                "lunette_po": float(l["sight_height_in"]),
                "vent_mph": nombre(l["wind_mph"]) or 0.0,
                "temp_f": float(l["temperature_f"]),
                "pression_inhg": float(l["pressure_inhg"]),
                "humidite_pct": float(l["humidity_pct"]),
                "altitude_ft": float(l["altitude_ft"] or 0),
                "source": l["source_url"],
                "conditions": l["conditions_source"],
                "lignes": [],
            }
        else:
            # Une table = un jeu d'entrées : le vérifier plutôt que le supposer.
            for cle_csv, cle_t in (("muzzle_velocity_fps", "v0_fps"), ("zero_range_yd", "zero_yd"),
                                   ("ballistic_coefficient", "cb"), ("sight_height_in", "lunette_po")):
                if float(l[cle_csv]) != t[cle_t]:
                    sys.exit("%s : %s change d'une ligne à l'autre de la même table." % (t["id"], cle_csv))
        yd = float(l["range_yd"])
        if yd == 0 or yd == t["zero_yd"]:
            continue
        ligne = {"yd": yd, "chute_po": nombre(l["ref_drop_in"]),
                 "derive_po": nombre(l["ref_wind_in"]), "vitesse_fps": nombre(l["ref_velocity_fps"])}
        if l["publisher_flag"]:
            ligne["signalement_du_banc"] = l["publisher_flag"]
        if all(ligne[k] is None for k in ("chute_po", "derive_po", "vitesse_fps")):
            continue
        t["lignes"].append(ligne)

    sortie = {
        "_provenance": {
            "produit_par": "scripts/gen_manufacturer_tables.py",
            "source": "Ballistic Calculator Accuracy Benchmark v0.1.0, passage du 2026-12-14",
            "page": "https://ballisticcalculator.com/benchmark",
            "fichier": "https://ballisticcalculator.com/data/files/benchmark/benchmark.csv",
            "sha256": empreinte,
            "lu_le": "2026-12-20",
            "licence": "CC BY 4.0",
            "attribution": "Ballistic Calculator (ballisticcalculator.com), Accuracy Benchmark v0.1.0. "
                           "Valeurs de référence publiées par Hornady Manufacturing et Federal "
                           "Ammunition, citées table par table (champ « source »).",
            "repris": "Entrées et valeurs PUBLIÉES (chute, dérive, vitesse) des lignes « primary » ; "
                      "ni les valeurs ni les écarts du solveur du site.",
            "conditions": "Hornady : 59 °F, 29,53 inHg, 78 % d'humidité, niveau de la mer. Federal : "
                          "59 °F, 29,53 inHg, niveau de la mer, vent traversier de 10 mph ; humidité "
                          "non donnée, 78 % pris par le banc.",
            "avertissement": "Ces tables sont elles-mêmes calculées par les fabricants. Elles "
                             "valident les conventions (zéro, hauteur de lunette, atmosphère, "
                             "modèle de traînée) et le code, pas la justesse sur le terrain.",
        },
        "tables": sorted(tables.values(), key=lambda t: t["id"]),
    }
    # Une table par ligne : le fichier se lit et se compare table par table.
    with open(SORTIE, "w", encoding="utf-8") as fh:
        fh.write('{\n "_provenance": ')
        json.dump(sortie["_provenance"], fh, ensure_ascii=False, indent=2)
        fh.write(',\n "tables": [\n')
        fh.write(",\n".join("  " + json.dumps(t, ensure_ascii=False, separators=(",", ":"))
                             for t in sortie["tables"]))
        fh.write("\n ]\n}\n")
    n = sum(len(t["lignes"]) for t in sortie["tables"])
    print("%s : %d tables, %d lignes." % (os.path.relpath(SORTIE, ROOT), len(sortie["tables"]), n))


if __name__ == "__main__":
    main()
