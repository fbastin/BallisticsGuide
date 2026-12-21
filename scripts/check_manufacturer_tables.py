#!/usr/bin/env python3
"""Confronte notre solveur 3-DOF aux tables de tir PUBLIÉES par Hornady et Federal.

    python3 scripts/check_manufacturer_tables.py             # sort en 1 si divergence
    python3 scripts/check_manufacturer_tables.py --verbose   # détaille chaque écart
    python3 scripts/check_manufacturer_tables.py --selftest  # prouve qu'il sait crier

CE QUE CE CONTRÔLE AJOUTE À `check_ballistics_reference.py`. Celui-là compare notre
solveur à un autre solveur (py-ballisticcalc) : deux calculs sur des entrées choisies
par nous. Celui-ci le compare à 519 tables que des fabricants ont publiées pour 251
cartouches, avec LEURS entrées : distance de zéro, hauteur de lunette, atmosphère
déclarée, modèle de traînée du CB imprimé. Il voit donc ce que l'autre ne voit pas :
une convention mal tenue (humidité, pression, hauteur de lunette, chute comptée depuis
l'axe du canon au lieu de la ligne de visée, CB G7 lu sur la table G1).

CE QUE CE CONTRÔLE N'EST PAS. Une mesure. Les tables des fabricants sont calculées,
Federal l'écrit lui-même : elles valident le code et les conventions, pas la justesse
sur le terrain. Quand une table s'écarte, la question « qui a raison » reste entière ;
la liste fermée EXCEPTIONS ci-dessous ne recueille que des pages dont l'incohérence est
établie par la page elle-même, jamais un écart qu'on ne sait pas expliquer.

LA RÉFÉRENCE EST GELÉE : `data/ballistics/manufacturer_tables.json`, produite par
`scripts/gen_manufacturer_tables.py` à partir du banc d'essai de ballisticcalculator.com
(v0.1.0, CC BY 4.0 ; voir sa provenance). Pas de réseau, pas de tiers à l'exécution.

LES TOLÉRANCES, en deux étages.
  Par point, ce que le tireur verrait : 0,1 mil de chute (un clic), ou 1 % de la chute
  publiée si c'est plus, comme dans check_ballistics_reference.py (une subsonique qui
  chute de 8 m à 500 yd s'écarte honnêtement de plus d'un clic) ; 0,1 mil de dérive ;
  3 % de vitesse restante. Ces seuils laissent passer les tables calculées avec un CB
  un peu différent de celui que la page imprime, qui sont nombreuses (jusqu'à 6 %
  d'écart de CB implicite, 2026-12-20) : ce bruit-là est celui des fabricants.
  En moyenne, ce qui trahit NOTRE solveur : le biais de vitesse restante, moyenné sur
  les points à 300 yd et au-delà, doit rester dans ±0,2 % (il vaut +0,07 %), et l'écart
  moyen de chute sous 0,02 mil (0,0082). Un CB faussé de 1 % ne fait sortir presque
  aucun point de sa tolérance, mais il porte le biais de vitesse à +0,43 % ou −0,30 % :
  c'est ce que l'autotest éprouve, avec une hauteur de lunette ignorée (écart moyen de
  chute 0,22 mil), faute de convention. Chiffres du 2026-12-20.

Le contrôle tourne sur le solveur JavaScript ; check_js_parity.py tient le Julia égal.
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JS = os.path.join(ROOT, "src", "CompetitionBallistics.js")
REFERENCE = os.path.join(ROOT, "data", "ballistics", "manufacturer_tables.json")

TOL_CHUTE_MIL = 0.10
TOL_CHUTE_REL = 0.01
TOL_DERIVE_MIL = 0.10
TOL_VITESSE_REL = 0.03
TOL_MOYENNE_CHUTE_MIL = 0.02
TOL_BIAIS_VITESSE = 0.002       # relatif, points à 300 yd et au-delà
BIAIS_DES_YD = 300

# Tables qui contredisent la page qui les publie. LISTE FERMÉE. Le CB « implicite » est
# celui qui fait retrouver à notre solveur la valeur publiée à la distance la plus
# lointaine (500 yd) ; deux grandeurs publiées indépendantes (chute et vitesse, ou
# dérive et vitesse) donnent le même, à 0,002 près : la table a été calculée avec ce
# CB-là, pas avec celui que la page imprime. Relevé le 2026-12-20. Une exception doit
# encore échouer : une entrée qui passe redevient une erreur, pour que la liste ne
# garde pas d'entrée morte.
EXCEPTIONS = {
    "hornady-270-win-130-gr.-cx-outfitter|standard":
        "trajectoire imprimée de signe inversé (+41,5 po à 500 yd, au-dessus de la ligne de "
        "visée au-delà du zéro ; −1,5 po à 100 yd pour un zéro à 200 yd) ; les valeurs "
        "absolues concordent",
    "hornady-223-rem-55-gr-hp-american-gunner|standard":
        "chute et vitesse impliquent un CB G1 de 0,223 ; la page imprime 0,254",
    "hornady-7mm-rem-mag-139-gr-interlock-sp-american-whitetail|standard":
        "chute et vitesse impliquent un CB G1 de 0,452 ; la page imprime 0,392",
    "hornady-270-win-130-gr-interlock-sp-american-whitetail|standard":
        "chute et vitesse impliquent un CB G1 de 0,461 ; la page imprime 0,409",
    "hornady-308-win-168-gr-a-max-black|standard":
        "chute et vitesse impliquent un CB G7 de 0,238 ; la page imprime 0,263",
    "hornady-22-250-rem-35-gr-ntx-superformance|standard":
        "chute et vitesse impliquent un CB G1 de 0,177 ; la page imprime 0,17",
    "federal-11-gm223m|long-range":
        "Gold Medal 69 gr SMK : la chute implique un CB G7 de 0,149 ; la page imprime 0,165",
    "federal-11-gm223m|velocity-energy-wind":
        "même page : vitesse et dérive impliquent un CB G7 de 0,152 et 0,151 ; imprimé 0,165",
}


def source_js(tables, perturbation):
    """Le pilote node : notre solveur, interpolé aux distances publiées (pas le point
    le plus proche : à 0,5 ms de pas, ~0,4 m de portée en trop fausserait la chute)."""
    return "\n".join([
        "const CB = require(%s);" % json.dumps(JS),
        "const EB = CB.ExteriorBallistics;",
        "const TABLES = %s;" % json.dumps(tables),
        "const PERTURBATION = %s;" % json.dumps(perturbation or {}),
        r'''
const YD = 0.9144, IN = 0.0254;
const sortie = [];
for (const t of TABLES) {
  const dernier = Math.max(...t.lignes.map(l => l.yd));
  const p = {
    massGrains: t.masse_gr, caliberIn: t.calibre_po, bc: t.cb * (PERTURBATION.cb || 1),
    dragModel: t.modele, muzzleVelFps: t.v0_fps,
    sightHeightIn: ("lunette_po" in PERTURBATION) ? PERTURBATION.lunette_po : t.lunette_po, zeroRangeYd: t.zero_yd, targetRangeYd: dernier + 50,
    tempF: t.temp_f, pressureInhg: t.pression_inhg, humidityPct: t.humidite_pct,
    altitudeFt: t.altitude_ft, pressureIsSeaLevel: false,
    // Vent traversier plein, venant de la gauche : la dérive publiée est positive.
    windSpeedMph: t.vent_mph, windAngleDeg: 90, windZones: [],
    // Les tables des fabricants sont du point-masse pur.
    enableCoriolis: false, enableSpinDrift: false, enableWindJump: false, inclineDeg: 0,
  };
  let traj;
  try { traj = EB.solveTrajectory(p); }
  catch (e) { sortie.push({ id: t.id, erreur: e.message }); continue; }
  const lignes = [];
  for (const l of t.lignes) {
    const cible = l.yd * YD;
    let i = 1;
    while (i < traj.length && traj[i].rangeM < cible) i++;
    if (i >= traj.length) { lignes.push({ yd: l.yd, absent: true }); continue; }
    const a = traj[i - 1], b = traj[i];
    const f = (cible - a.rangeM) / (b.rangeM - a.rangeM);
    const lerp = (x, y) => x + f * (y - x);
    lignes.push({ yd: l.yd, chute_po: lerp(a.dropM, b.dropM) / IN,
                  derive_po: lerp(a.windageM, b.windageM) / IN,
                  vitesse_fps: lerp(a.vTotal, b.vTotal) / 0.3048 });
  }
  sortie.push({ id: t.id, lignes });
}
process.stdout.write(JSON.stringify(sortie));
'''])


def executer_js(source):
    fd, chemin = tempfile.mkstemp(suffix=".js")
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(source)
    try:
        p = subprocess.run(["node", chemin], capture_output=True, text=True, timeout=900)
        if p.returncode != 0:
            sys.exit("node a échoué :\n%s" % (p.stderr or p.stdout)[-2000:])
        return json.loads(p.stdout)
    finally:
        os.unlink(chemin)


def mil(ecart_po, yd):
    return ecart_po / (yd * 36.0) * 1000.0


def comparer(reference, perturbation=None):
    """Rend un bilan : points, écart moyen de chute, biais de vitesse, écarts par table.

    `perturbation` (autotest seulement) : {"cb": facteur} ou {"lunette_po": valeur}."""
    tables = reference["tables"]
    nous = {o["id"]: o for o in executer_js(source_js(tables, perturbation))}
    ecarts = {}          # id → [(yd, grandeur, publié, nous, message)]
    somme, n_chutes, n_points = 0.0, 0, 0
    biais, n_biais = 0.0, 0
    for t in tables:
        o = nous.get(t["id"])
        if o is None or "erreur" in o:
            ecarts.setdefault(t["id"], []).append(
                (None, "table", None, None, "notre solveur : " + (o or {}).get("erreur", "absent")))
            continue
        par_yd = {l["yd"]: l for l in o["lignes"]}
        hors_moyenne = t["id"] in EXCEPTIONS
        for ref in t["lignes"]:
            yd, mien = ref["yd"], par_yd.get(ref["yd"])
            if mien is None or mien.get("absent"):
                ecarts.setdefault(t["id"], []).append((yd, "portée", None, None, "non atteinte"))
                continue
            n_points += 1
            if ref["chute_po"] is not None:
                d = mil(mien["chute_po"] - ref["chute_po"], yd)
                if not hors_moyenne:
                    somme += abs(d)
                    n_chutes += 1
                if abs(d) > max(TOL_CHUTE_MIL, mil(TOL_CHUTE_REL * abs(ref["chute_po"]), yd)):
                    ecarts.setdefault(t["id"], []).append(
                        (yd, "chute", ref["chute_po"], mien["chute_po"], "%+.3f mil" % d))
            if ref["derive_po"] is not None:
                d = mil(mien["derive_po"] - ref["derive_po"], yd)
                if abs(d) > TOL_DERIVE_MIL:
                    ecarts.setdefault(t["id"], []).append(
                        (yd, "dérive", ref["derive_po"], mien["derive_po"], "%+.3f mil" % d))
            if ref["vitesse_fps"] is not None:
                d = (mien["vitesse_fps"] - ref["vitesse_fps"]) / ref["vitesse_fps"]
                if not hors_moyenne and yd >= BIAIS_DES_YD:
                    biais += d
                    n_biais += 1
                if abs(d) > TOL_VITESSE_REL:
                    ecarts.setdefault(t["id"], []).append(
                        (yd, "vitesse", ref["vitesse_fps"], mien["vitesse_fps"], "%+.1f %%" % (100 * d)))
    return {"points": n_points, "chutes": n_chutes, "ecarts": ecarts,
            "moyenne": somme / n_chutes if n_chutes else float("nan"),
            "biais": biais / n_biais if n_biais else float("nan"), "n_biais": n_biais}


def globaux(bilan):
    """Les deux seuils moyens dépassés, en clair (liste vide si aucun)."""
    out = []
    if not bilan["moyenne"] <= TOL_MOYENNE_CHUTE_MIL:
        out.append("écart moyen de chute %.4f mil > %.2f" % (bilan["moyenne"], TOL_MOYENNE_CHUTE_MIL))
    if not abs(bilan["biais"]) <= TOL_BIAIS_VITESSE:
        out.append("biais de vitesse %+.3f %% hors de ±%.1f %%" % (100 * bilan["biais"], 100 * TOL_BIAIS_VITESSE))
    return out


def verdict(bilan):
    """Rend (problèmes, exceptions confirmées). Un problème est une ligne à afficher."""
    problemes, confirmees = [], 0
    for tid, liste in bilan["ecarts"].items():
        if tid in EXCEPTIONS:
            confirmees += 1
        else:
            problemes.append((tid, liste))
    mortes = [tid for tid in EXCEPTIONS if tid not in bilan["ecarts"]]
    return problemes, confirmees, mortes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--selftest", action="store_true",
                    help="fausse le CB de 1 %% et exige que le contrôle le voie")
    args = ap.parse_args()

    with open(REFERENCE, encoding="utf-8") as fh:
        reference = json.load(fh)
    ids = {t["id"] for t in reference["tables"]}
    inconnues = [tid for tid in EXCEPTIONS if tid not in ids]
    if inconnues:
        print("EXCEPTIONS désigne des tables absentes de la référence : %s" % ", ".join(inconnues))
        return 1

    # L'autotest est bloquant, comme ceux des autres contrôles : un CB faussé de 1 %
    # dans un sens puis dans l'autre doit faire crier le contrôle les deux fois. Sinon
    # son silence ne prouve rien.
    if args.selftest:
        essais = [("CB × 1,01", {"cb": 1.01}), ("CB × 0,99", {"cb": 0.99}),
                  ("hauteur de lunette ignorée", {"lunette_po": 0.0})]
        for nom, perturbation in essais:
            bilan = comparer(reference, perturbation)
            problemes, _, _ = verdict(bilan)
            moyens = globaux(bilan)
            if not problemes and not moyens:
                print("AUTOTEST ÉCHOUÉ : %s ne fait rien crier (biais %+.3f %%, moyenne %.4f mil)."
                      " Le contrôle est muet." % (nom, 100 * bilan["biais"], bilan["moyenne"]))
                return 1
            print("Autotest : %s → %s ; %d table(s) hors tolérance. OK."
                  % (nom, "; ".join(moyens) or "seuils moyens tenus", len(problemes)))
        return 0

    prov = reference.get("_provenance", {})
    bilan = comparer(reference)
    problemes, confirmees, mortes = verdict(bilan)
    print("Tables publiées (%s, lu le %s) : %d tables, %d points, %d chutes."
          % (prov.get("source", "?"), prov.get("lu_le", "?"),
             len(reference["tables"]), bilan["points"], bilan["chutes"]))
    print("  Chute : écart moyen %.4f mil (seuil %.2f). Vitesse à %d yd et au-delà : biais %+.3f %%"
          " sur %d points (seuil ±%.1f %%)." % (bilan["moyenne"], TOL_MOYENNE_CHUTE_MIL, BIAIS_DES_YD,
                                               100 * bilan["biais"], bilan["n_biais"], 100 * TOL_BIAIS_VITESSE))
    print("  %d table(s) écartée(s) : la page se contredit (EXCEPTIONS)." % confirmees)
    code = 0
    for m in globaux(bilan):
        print("  /!\\ %s : erreur systématique probable du solveur." % m)
        code = 1
    if mortes:
        print("  /!\\ Exception(s) qui passent désormais : la retirer d'EXCEPTIONS, ou comprendre"
              " pourquoi le solveur a bougé :")
        for tid in mortes:
            print("     %s" % tid)
        code = 1
    if problemes:
        print("  /!\\ %d table(s) hors tolérance :" % len(problemes))
        for tid, liste in problemes:
            print("     %s" % tid)
            for yd, grandeur, a, b, why in (liste if args.verbose else liste[:3]):
                if a is None:
                    print("        %s : %s" % (grandeur, why))
                else:
                    print("        %5.0f yd  %-8s publié %10.2f   nous %10.2f   (%s)" % (yd, grandeur, a, b, why))
            if not args.verbose and len(liste) > 3:
                print("        … %d autres (--verbose)" % (len(liste) - 3))
        code = 1
    if code == 0:
        print("  OK — notre solveur reproduit les tables publiées.")
    else:
        print("\n  -> Une table de fabricant est calculée, pas mesurée : vérifier sur la page"
              " (CB imprimé, conditions) avant de toucher au solveur. Toute correction va dans"
              " les DEUX sources — CompetitionBallistics.js ET CompetitionBallistics.jl.")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
