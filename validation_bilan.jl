# Le bilan d'erreurs du manuel (table tab:error_budget, chapitre "Error Budget
# and Sensitivity Analysis"), regenere par le solveur, et ce que disent les
# sources de chaque incertitude.
#
# POURQUOI CE FICHIER. Le 2026-12-09 (manuel v3.10) la table a ete recalculee
# a angle de depart constant, par un script qui n'a pas ete garde. Ses chiffres
# n'avaient donc aucun banc, et ses incertitudes aucune source. Ce fichier
# refait chaque ligne et echoue si l'une s'ecarte de la table de plus de
# 0,06 po (l'arrondi du dixieme).
#
# LE CAS. 6,5 Creedmoor, 140 gr, CB G7 0,311, 2700 fps, zero a 100 yd,
# atmosphere OACI, cible a 1000 yd, pas 1:8, balle de 1,407 po : la longueur
# que publie Berger pour la 140 gr Hybrid Target (Bullet Reference Charts,
# reference 26414). Jusqu'au 2026-12-19 la table ne donnait ni le pas ni la
# longueur, et ce fichier prenait 1,35 po, choisi pour redonner ses 8,1 po de
# derive gyroscopique ; la longueur publiee en donne 7,6. Les
# lignes verticales gardent l'angle de depart de la charge nominale, comme une
# arme zerotee une fois (l'ecart de zero est rattrape par elevation_moa).
#
# LES SOURCES (2026-12-10). Convention : une incertitude "+-" de la table est
# un ECART-TYPE, comme dans le bilan d'erreurs de l'US Army, von Wahlde & Metz,
# ARL-TR-2065 (1999, heberge), p. 7 : "given as one standard deviation (sigma)
# values" -- c'est la seule lecture sous laquelle la somme quadratique du
# "Key insight" a un sens. Les bornes de la WEZ de Litz (Applied Ballistics,
# 3e ed., table 16.1 p. 272, note 22) sont, elles, des intervalles a 95 % :
# sigma = la moitie.
#   - Vitesse +-10 fps : l'ecart-type coup a coup du niveau "haute confiance"
#     de Litz (rechargement soigne) ; ARL prend 15 ft/s en biais d'une occasion
#     a l'autre ET 15 en aleatoire (p. 10, 16-17, d'apres McCoy 1993).
#   - CB +-3 % : AUCUNE source ne donne un sigma de CB ; ni ARL ni la WEZ de
#     Litz n'en comptent. Ce qui existe : la repetabilite d'un CB mesure (Litz,
#     +-1 %, p. 28 ; la methode a deux chronographes de l'USAFA, ~3 %, Halloran
#     et al. 2012, p. 1) et l'ecart d'un CB ANNONCE au mesure (Halloran,
#     table 1 p. 3 : mediane +11,8 % sur 21 balles, une a +44,8 % ; Litz,
#     "15 % or more in both directions", p. 28), qui est un biais a corriger
#     par le truing, pas un sigma.
#   - Vent +-2 mph : entre les niveaux "moyen" (+-2,5 mph a 95 %, sigma 1,25)
#     et "bas" (+-4, sigma 2) de Litz ; ARL, observateur sans capteur :
#     sigma 5 mph en biais, suppose "generous" (p. 12), et 3 mph coup a coup,
#     tire de mesures d'anemometre (p. 13).
#   - Direction +-10 deg : sans source. Litz et ARL comptent la direction dans
#     l'incertitude du vent traversier.
#   - Temperature +-10 F : ARL p. 17, la temperature non mesuree entre le
#     zero et le tir, supposee.
#   - Distance +-5 yd : le sigma du niveau "moyen" de Litz (+-10 yd a 95 %) ;
#     ARL : 5 % de la distance au telemetre MELIOS, "arbitrarily" pris au milieu
#     de mesures de terrain de 3,4 a 9,3 % (p. 14).
# ARL compte en plus le devers (sigma 1 deg, p. 10 et 16), l'erreur de zero
# (0,04 a 0,09 mil) et le pointage (0,1 mil) : calcules en fin de fichier.

include(joinpath(@__DIR__, "src", "CompetitionBallistics.jl"))
using Printf
import .CompetitionBallistics.ExteriorBallistics: ShotParameters, solve_trajectory, find_zero_angle,
       wind_jump_rad

const POUCES = 39.37007874
const R = 914.4                                 # 1000 yd
const BASE = ShotParameters(mass_grains = 140.0, caliber_in = 0.264, bc = 0.311, muzzle_vel_fps = 2700.0,
                            twist_in = 8.0, bullet_length_in = 1.407, target_range_yd = 1040.0,
                            enable_coriolis = false, enable_spin_drift = false)

function a_la_distance(p, champ; x = R)
    t = solve_trajectory(p)
    i = findfirst(s -> s.range_m >= x, t)
    a, b = t[i-1], t[i]
    return getfield(a, champ) + (x - a.range_m) / (b.range_m - a.range_m) * (getfield(b, champ) - getfield(a, champ))
end
const θ0 = find_zero_angle(BASE)
# meme angle de depart que la charge nominale : le zero n'est pas refait
angle_fixe(p) = ShotParameters(p; elevation_moa = (θ0 - find_zero_angle(p)) * 10800 / pi)
demi(f, a, b) = abs(f(b) - f(a)) / 2 * POUCES
# Erreur de distance : la hausse est affichee pour la distance estimee R + d,
# la cible est a R ; l'ecart vertical est R [a(R + d) - a(R)], a(x) = h(x)/x la
# chute vue comme un angle (chapitre de la dispersion, S_R = R |da/dR|).
# Jusqu'au 2026-12-19 ce fichier prenait la chute h(R + d) elle-meme, comme si
# la hausse etait juste et la cible deplacee sans que le tireur le sache, mais
# la ligne de visee restant pointee sur R : cela comptait en trop la descente
# de la ligne de mire, 4,5 po au lieu de 2,8 pour sigma = 5 yd.
mal_estimee(d) = R * (a_la_distance(BASE, :drop_m; x = R + 0.9144d) / (R + 0.9144d) - a_la_distance(BASE, :drop_m) / R)

lignes = [
    ("Vitesse initiale +-10 fps", "V", 3.1,
     demi(dv -> a_la_distance(angle_fixe(ShotParameters(BASE; muzzle_vel_fps = 2700 + dv)), :drop_m), -10, 10)),
    ("CB +-3 %", "V", 5.8,
     demi(k -> a_la_distance(angle_fixe(ShotParameters(BASE; bc = 0.311k)), :drop_m), 0.97, 1.03)),
    ("CB +-3 % (vent 10 mph)", "H", 3.0,
     demi(k -> a_la_distance(ShotParameters(BASE; bc = 0.311k, wind_speed_mph = 10.0), :windage_m), 0.97, 1.03)),
    ("Vent +-2 mph (10 mph travers)", "H", 14.7,
     demi(w -> a_la_distance(ShotParameters(BASE; wind_speed_mph = w), :windage_m), 8, 12)),
    ("Vent +-2 mph, saut vertical", "V", 0.7,
     demi(w -> a_la_distance(ShotParameters(BASE; wind_speed_mph = w), :drop_m), 8, 12)),
    ("Direction +-10 deg (10 mph de 60 deg)", "H", 6.3,
     demi(a -> a_la_distance(ShotParameters(BASE; wind_speed_mph = 10.0, wind_angle_deg = a), :windage_m), 50, 70)),
    ("Temperature +-10 F", "V", 2.9,
     demi(dT -> a_la_distance(angle_fixe(ShotParameters(BASE; temp_F = 59 + dT)), :drop_m), -10, 10)),
    ("Distance +-5 yd", "V", 2.8,
     demi(mal_estimee, -5, 5)),
    ("Derive gyroscopique", "H", 7.6,
     abs(a_la_distance(ShotParameters(BASE; enable_spin_drift = true), :spin_drift_m)) * POUCES),
    ("Coriolis 45 N, tir vers l'est", "V", 2.5,
     abs(a_la_distance(ShotParameters(BASE; enable_coriolis = true, azimuth_deg = 90.0), :drop_m)
         - a_la_distance(BASE, :drop_m)) * POUCES),
    ("Coriolis 45 N", "H", 2.5,
     abs(a_la_distance(ShotParameters(BASE; enable_coriolis = true), :windage_m)) * POUCES),
]

println("Bilan d'erreurs, 6,5 CM 140 gr a 1000 yd (pouces)")
println("  ligne                                    axe   manuel   solveur")
for (nom, axe, manuel, calc) in lignes
    @printf("  %-40s  %s    %5.1f    %6.2f\n", nom, axe, manuel, calc)
end
for (nom, axe, manuel, calc) in lignes
    abs(calc - manuel) <= 0.06 || error("bilan d'erreurs, $nom : $(round(calc, digits = 2)) po, la table dit $manuel")
end

rss(xs) = sqrt(sum(abs2, xs))
val(n) = lignes[findfirst(l -> l[1] == n, lignes)][4]
vert = rss(val.(["Vitesse initiale +-10 fps", "CB +-3 %", "Vent +-2 mph, saut vertical", "Temperature +-10 F", "Distance +-5 yd"]))
horiz = rss(val.(["CB +-3 % (vent 10 mph)", "Vent +-2 mph (10 mph travers)", "Direction +-10 deg (10 mph de 60 deg)"]))
vent = rss(val.(["Vent +-2 mph (10 mph travers)", "Direction +-10 deg (10 mph de 60 deg)"]))
@printf("\n  somme quadratique : vent seul %.1f, horizontal %.1f, vertical %.1f po\n", vent, horiz, vert)

# La conclusion "le vent domine" suppose un telemetre : au niveau "bas" de Litz
# (+-50 yd a 95 %, sigma 25 yd : distance estimee au reticule ou a l'oeil),
# la distance rejoint le vent.
dist25 = demi(mal_estimee, -25, 25)
dist05 = demi(mal_estimee, -0.5, 0.5)
vert25 = rss(val.(["Vitesse initiale +-10 fps", "CB +-3 %", "Vent +-2 mph, saut vertical", "Temperature +-10 F"]) ∪ [dist25])
@printf("  distance, sigma 25 yd (Litz \"bas\") : %.1f po ; sigma 0,5 yd (laser, \"haut\") : %.1f po\n", dist25, dist05)
@printf("  vertical sans telemetre (distance sigma 25 yd) : %.1f po, contre %.1f pour le vent\n", vert25, vent)
for (nom, manuel, calc) in (("distance sigma 25 yd", 14.0, dist25), ("distance sigma 0,5 yd", 0.3, dist05),
                            ("vertical, telemetre", 8.0, vert), ("vertical sans telemetre", 16.0, vert25),
                            ("vent seul", 16.0, vent))
    abs(calc - manuel) <= 0.5 || error("bilan, $nom : $(round(calc, digits = 2)) po, le texte dit $manuel")
end

# Sources qu'ARL-TR-2065 compte et que la table omet (p. 10).
cu = -a_la_distance(BASE, :drop_m) / R          # hausse affichee pour 1000 yd, rad
θb = θ0 + cu                                    # angle du canon sur la ligne de visee
devers = R * sin(θb) * sin(deg2rad(1.0)) * POUCES
@printf("\n  ARL, devers sigma 1 deg (angle canon/visee %.1f MOA) : %.1f po en horizontal\n", θb * 10800 / pi, devers)
@printf("  ARL, pointage 0,1 mil : %.1f po par axe ; zero 0,04 a 0,09 mil : %.1f a %.1f po\n",
        1e-4 * R * POUCES, 0.4e-4 * R * POUCES, 0.9e-4 * R * POUCES)
J = wind_jump_rad(ShotParameters(BASE; wind_speed_mph = 1.0)) * 10800 / pi
@printf("  saut du au vent : %.3f MOA par mph de plein travers (pas a droite, vent de gauche)\n", J)

println("""

  LECTURE
  1. Toutes les lignes de la table se retrouvent a 0,06 po pres. Le saut
     vertical du au vent (ajoute le 2026-12-10) donne a la ligne du vent
     0,7 po de vertical ; le total vertical n'en bouge pas.
  2. Les incertitudes sont des ecarts-types (convention d'ARL-TR-2065, p. 7).
     Lues comme des bornes a 95 % a la maniere de Litz, vent, direction et
     distance seraient a diviser par deux, la vitesse non (c'est un SD).
  3. "Le vent domine" vaut avec un telemetre. Distance estimee au reticule
     (Litz "bas"), la distance seule egale presque le vent, et le total
     vertical le rejoint.
  4. ARL compte un devers de 1 deg : a 1000 yd, plus que la ligne du CB.
     Un niveau a bulle le supprime ; la table ne le compte pas.
""")
