# Ce qu'un 4-DOF (point materiel modifie) aurait predit pour les deux seules
# derives MESUREES que Litz publie, nourri des coefficients que le site sait
# ESTIMER. Essai du 2026-12-09 ; conclusion dans le ROADMAP du site (entree
# 4-DOF) : le chantier reste ferme.
#
# LES MESURES (Litz, Applied Ballistics for Long Range Shooting, 3e ed.,
# p. 98-103). Deux carabines 1:10, l'une a pas a droite, l'autre a gauche,
# tirees ensemble, zero commun a 100 yd ; le vent les deplace pareillement, la
# derive gyroscopique est la demi-separation des groupes a 1000 yd. Depuis le
# zero a 100 yd :
#     Berger 175 gr OTM Tactical    11,4 po  (IC 95 % 10,1-12,7)   formule 10,4
#     Berger 185 gr Juggernaut       6,7 po  (IC 95 %  6,0- 7,4)   formule  8,8
# 37 F, 28,95 inHg, 70 % HR ; 2660 et 2630 fps ; G7 0,258 et 0,283.
# La formule de Litz, elle, est tiree surtout de 6-DOF sur aerodynamique
# predite (p. 96-97) : ces deux tirs sont venus apres, pour la controler.
#
# LE MODELE. Angle de repos aR = 2 Ix p g / (rho S d V^3 C_Ma), force laterale
# (rho/2) V^2 S C_La aR, et la trainee qui freine la vitesse laterale comme
# l'avance (l'oubli corrige le 2026-12-09 dans validation_derive*.jl). Tir
# tendu : la portee avance a V, sans composante verticale.
#
# CE QUE LE SITE SAIT FOURNIR, ET RIEN DE PLUS
#   - Ix, Iy, centre de gravite : bullet_inertia, sur les cotes publiees par
#     Berger (longueur, ogive, culot) ;
#   - C_La, C_Ma : IntLift de McCoy, 7 % d'ecart median sur le .308 de son
#     annexe A, biais de +5 a +16 % sur C_Ma ;
#   - Sg : regle de Miller sur la longueur Berger. Deux variantes : C_Ma
#     d'IntLift tel quel (« intlift »), ou recale pour que Sg a la bouche
#     egale Miller (« miller »), comme le ferait un PMM qui elimine C_Ma ;
#   - trainee : G7 et le CB de Litz ; amortissement du roulis C_lp emprunte au
#     .308 168 gr de McCoy, faute de mieux.
#   Berger ne publie ni le type d'ogive ni l'angle du culot : Rt/R 0,5 (secante)
#   et 1,0 (tangente), culot 7 et 9 deg, ENCADRES. Meplat 0,20 cal suppose.
#
# DEPENDANCES HORS DEPOT. IntLift n'est pas verse, selon la regle du projet
# sur les documents sources : jbmballistics.com/downloads.html, fichier
# intlift.txt (« The BASIC programs were given to me by the late Robert L.
# McCoy and posted here with his knowledge »). Il s'execute par l'interpreteur
# scripts/tinybasic.py du depot du site. Chemins par les variables INTLIFT_BAS
# et TINYBASIC_PY ; a defaut, la disposition du site, ou ce depot est le
# sous-module BallisticsGuide :
#     ../scripts/tinybasic.py   et   ../admin-data/ballistics/mccoy_basic/intlift.bas
#
# CONTROLE. Le meme calcul, sur le .308 168 gr de McCoy et ses coefficients
# MESURES, doit redonner les 9,3 po qu'il publie a 1000 yd (section 1), faute
# de quoi le script s'arrete.
#
# LA MARGE DU CALCULATEUR. La section 4 passe les deux tirs au solveur du site
# (formule de Litz corrigee, Sg de Miller) : c'est la base mesuree de
# SPIN_DRIFT_UNCERTAINTY (+-25 %), et le script s'arrete si l'une des deux
# mesures en sort. La section 5 y ajoute une troisieme derive mesuree, celle de
# la balle M1906 dans le manuel du fusil M1903 de 1911, sous la meme garde.

include(joinpath(@__DIR__, "src", "CompetitionBallistics.jl"))
using Printf
import .CompetitionBallistics.SixDOF: mccoy_308_168_shot, initial_spin_rate,
       bullet_inertia, BulletGeometry,
       MCCOY_308_168_CD0, MCCOY_308_168_CLA, MCCOY_308_168_CMA0, MCCOY_308_168_CLP
import .CompetitionBallistics.DragModels: interp_table, cd_g7_spline
import .CompetitionBallistics.BallisticUtils: miller_stability
import .CompetitionBallistics.ExteriorBallistics: ShotParameters, solve_trajectory,
       SPIN_DRIFT_UNCERTAINTY, miller_sg, spin_drift_inches

const G = 9.80665

function dependance(var, relatif, ou)
    p = get(ENV, var, normpath(joinpath(@__DIR__, "..", relatif)))
    isfile(p) && return p
    println(stderr, "Introuvable : $p\n  Donner le chemin par la variable $var ($ou).")
    exit(2)
end
const TINYBASIC = dependance("TINYBASIC_PY", joinpath("scripts", "tinybasic.py"),
                             "scripts/tinybasic.py du depot du site")
const INTLIFT = dependance("INTLIFT_BAS", joinpath("admin-data", "ballistics", "mccoy_basic", "intlift.bas"),
                           "intlift.txt de jbmballistics.com/downloads.html")

"""Table d'IntLift : colonnes Mach, C_La, C_Ma. Entrees : diametre (mm),
longueur, ogive (cal), Rt/R, culot (cal), diametre du culot (cal), meplat (cal),
centre de gravite (cal depuis le nez)."""
function intlift(dmm, L, nez, rtr, lbt, db, dm, cgn)
    args = string.([dmm, L, nez, rtr, lbt, db, dm, cgn])
    out = read(Cmd(`python3 $TINYBASIC $INTLIFT $args X N N`; dir = dirname(INTLIFT)), String)
    i = findfirst("MACH\tCLA", out)
    i === nothing && error("sortie d'IntLift non reconnue :\n" * first(out, 600))
    lignes = Vector{Vector{Float64}}()
    for l in split(out[first(i):end], '\n')
        v = tryparse.(Float64, split(strip(l)))
        length(v) == 4 && !any(isnothing, v) && push!(lignes, Float64.(v))
    end
    T = reduce(vcat, permutedims.(lignes))
    return (cla = T[:, [1, 2]], cma = T[:, [1, 3]])
end

"""Derive par l'angle de repos, de la bouche a `portee_m`. `cd(M)` donne la
trainee, `cla(M)` et `cma(M)` les derivees aerodynamiques. Rend la derive (m),
la derive a `jalon_m` (m) et le temps de vol (s)."""
function derive(; m, d, Ix, v0, p0, rho, a, cd, cla, cma, portee_m, jalon_m = NaN, dt = 2e-5)
    S = pi * d^2 / 4
    x = z = vz = t = 0.0; v = v0; p = p0; zj = NaN
    while x < portee_m
        M  = v / a
        kd = rho * S * cd(M) * v / (2m)
        aR = 2Ix * p * G / (rho * S * d * v^3 * cma(M))
        az = rho * S * v^2 * cla(M) * aR / (2m) - kd * vz
        v -= kd * v * dt
        p += rho * S * d^2 * v * interp_table(MCCOY_308_168_CLP, M) * p / (2Ix) * dt
        vz += az * dt; z += vz * dt; x += v * dt; t += dt
        isnan(zj) && x >= jalon_m && (zj = z)
    end
    return z, zj, t
end

const IN = 0.0254
const YD = 0.9144
const GR = 0.06479891e-3

# ---------------------------------------------------------------------------
# 1. CONTROLE : le .308 168 gr de McCoy (annexe A), 2600 fps, pas de 12 po,
#    atmosphere standard. Coefficients mesures, puis IntLift sur sa geometrie.
println("1. CONTROLE : .308 168 gr de McCoy, 2600 fps, 1:12, 1000 yd\n")
sp = mccoy_308_168_shot()
const D308 = 0.308IN
il168 = intlift(7.82, 3.98, 2.26, 1.0, 0.51, 0.7645, 0.25, 2.441)
z168 = Dict{String,Float64}()
for (nom, cla, cma) in (("coefficients mesures", M -> interp_table(MCCOY_308_168_CLA, M),
                                                  M -> interp_table(MCCOY_308_168_CMA0, M)),
                        ("IntLift", M -> interp_table(il168.cla, M), M -> interp_table(il168.cma, M)))
    v0 = 2600 * 0.3048
    z, _, t = derive(m = 168GR, d = D308, Ix = sp.Ix, v0 = v0, p0 = initial_spin_rate(v0, 12IN),
                     rho = 1.225, a = 340.3, cd = M -> interp_table(MCCOY_308_168_CD0, M),
                     cla = cla, cma = cma, portee_m = 1000YD)
    z168[nom] = z / IN
    @printf("   %-22s %5.2f po   (t = %.3f s)\n", nom, z / IN, t)
end
@printf("   McCoy publie 9,3 po ; IntLift s'en ecarte de %+.0f %%.\n\n",
        100 * (z168["IntLift"] / z168["coefficients mesures"] - 1))
abs(z168["coefficients mesures"] / 9.3 - 1) < 0.01 ||
    error("le calcul ne redonne plus les 9,3 po de McCoy : rien de ce qui suit ne vaut")

# ---------------------------------------------------------------------------
# 2. LES DEUX TIRS DE LITZ
# Atmosphere des tirs : 37 F, 28,95 inHg, 70 % HR.
const TK  = (37 - 32) * 5 / 9 + 273.15
const PV  = 0.70 * 610.94 * exp(17.625 * (TK - 273.15) / (TK - 273.15 + 243.04))
const RHO = (28.95 * 3386.39 - PV) / (287.05 * TK) + PV / (461.5 * TK)
const A   = 20.05 * sqrt(TK)
const TW  = 10IN

# Cotes publiees par Berger (pouces) : longueur, ogive, culot.
balles = [
    (nom = "Berger 175 gr OTM", gr = 175.0, oal = 1.261, nez = 0.755, bt = 0.215,
     g7 = 0.258, v0 = 2660.0, sg_litz = 2.24, mesure = 11.4, ic = (10.1, 12.7), formule = 10.4),
    (nom = "Berger 185 gr Juggernaut", gr = 185.0, oal = 1.355, nez = 0.789, bt = 0.223,
     g7 = 0.283, v0 = 2630.0, sg_litz = 1.91, mesure = 6.7, ic = (6.0, 7.4), formule = 8.8)]

println("2. LES DEUX TIRS DE LITZ (1:10, zero a 100 yd, derive de 100 a 1000 yd)")
@printf("   air : rho = %.4f kg/m3, son a %.1f m/s\n\n", RHO, A)
res = Dict{Tuple{String,Float64,Float64,Symbol},Float64}()
for b in balles
    m = b.gr * GR; Lc = b.oal / 0.308
    v0 = b.v0 * 0.3048; p0 = initial_spin_rate(v0, TW)
    sgm = miller_stability(mass_gr = b.gr, caliber_in = 0.308, bullet_length_in = b.oal, twist_in = 10.0,
                           muzzle_vel_fps = b.v0, temp_F = 37.0, pressure_inhg = 28.95)
    i7 = (b.gr / 7000 / 0.308^2) / b.g7
    @printf("   %s : %.1f po mesures (IC 95 %% %.1f-%.1f), formule %.1f ; Sg Miller %.2f (Litz %.2f)\n",
            b.nom, b.mesure, b.ic[1], b.ic[2], b.formule, sgm, b.sg_litz)
    println("     Rt/R  culot   Iy/Ix  CG nez   Sg IntLift   derive intlift   derive miller")
    for rtr in (0.5, 1.0), bt_deg in (7.0, 9.0)
        geo = BulletGeometry(nose_frac = b.nez / b.oal, meplat_cal = 0.20,
                             bt_len_cal = b.bt / 0.308, bt_deg = bt_deg)
        Ix, Iy, cg = bullet_inertia(m, D308, b.oal * IN; geometry = geo)
        cgn = Lc - cg / D308                     # bullet_inertia compte depuis le culot
        il = intlift(7.823, Lc, b.nez / 0.308, rtr, b.bt / 0.308,
                     1 - 2 * (b.bt / 0.308) * tand(bt_deg), 0.20, cgn)
        sgi = Ix^2 * p0^2 / (2RHO * Iy * (pi * D308^2 / 4) * D308 * v0^2 * interp_table(il.cma, v0 / A))
        for mode in (:intlift, :miller)
            k = mode === :miller ? sgi / sgm : 1.0   # C_Ma recale : Sg bouche = Miller
            z, z100, _ = derive(m = m, d = D308, Ix = Ix, v0 = v0, p0 = p0, rho = RHO, a = A,
                                cd = M -> i7 * cd_g7_spline(M), cla = M -> interp_table(il.cla, M),
                                cma = M -> k * interp_table(il.cma, M), portee_m = 1000YD, jalon_m = 100YD)
            res[(b.nom, rtr, bt_deg, mode)] = (z - 10z100) / IN
        end
        @printf("     %.1f   %2.0f deg   %5.2f   %5.2f      %4.2f         %5.2f po         %5.2f po\n",
                rtr, bt_deg, Iy / Ix, cgn, sgi, res[(b.nom, rtr, bt_deg, :intlift)],
                res[(b.nom, rtr, bt_deg, :miller)])
    end
    println()
end

# ---------------------------------------------------------------------------
# 3. BILAN
println("3. BILAN, toutes variantes confondues (ogive, culot, intlift/miller)\n")
println("   balle                       mesuree   formule   4-DOF estime          ecart 4-DOF")
for b in balles
    zs = [v for (k, v) in res if k[1] == b.nom]
    @printf("   %-26s  %5.1f     %5.1f     %5.2f a %5.2f po    %+4.0f a %+4.0f %%\n",
            b.nom, b.mesure, b.formule, minimum(zs), maximum(zs),
            100 * (minimum(zs) / b.mesure - 1), 100 * (maximum(zs) / b.mesure - 1))
end
rap = [res[(balles[2].nom, k...)] / res[(balles[1].nom, k...)]
       for k in Iterators.product((0.5, 1.0), (7.0, 9.0), (:intlift, :miller))]
@printf("\n   rapport 185/175 : mesure %.2f, formule %.2f, 4-DOF %.2f a %.2f\n",
        balles[2].mesure / balles[1].mesure, balles[2].formule / balles[1].formule,
        minimum(rap), maximum(rap))
ogive = [abs(res[(b.nom, 0.5, bd, :intlift)] / res[(b.nom, 1.0, bd, :intlift)] - 1)
         for b in balles, bd in (7.0, 9.0)]
@printf("   effet de l'ogive seule (Rt/R 0,5 contre 1,0, variante intlift) : %.0f a %.0f %%\n",
        100minimum(ogive), 100maximum(ogive))

# ---------------------------------------------------------------------------
# 4. CE QU'AFFICHE LE CALCULATEUR DU SITE
# Meme air, meme vitesse, G7 de Litz ; derive de spin_drift_inches au Sg de
# Miller sur le temps de vol du solveur 3-DOF, prise comme les mesures : depuis
# le zero a 100 yd.
function derive_site(b)
    p = ShotParameters(mass_grains = b.gr, caliber_in = 0.308, bc = b.g7, drag_model = :G7,
                       muzzle_vel_fps = b.v0, temp_F = 37.0, pressure_inhg = 28.95,
                       humidity_pct = 70.0, twist_in = 10.0, bullet_length_in = b.oal,
                       enable_coriolis = false)
    tr = solve_trajectory(p)
    function a(x)
        i = findfirst(pt -> pt.range_m >= x, tr)
        u, w = tr[i - 1], tr[i]
        return u.spin_drift_m + (x - u.range_m) / (w.range_m - u.range_m) * (w.spin_drift_m - u.spin_drift_m)
    end
    return (a(1000YD) - 10a(100YD)) / IN
end
@printf("\n4. LE CALCULATEUR DU SITE, et sa marge de +-%.0f %%\n\n", 100SPIN_DRIFT_UNCERTAINTY)
println("   balle                       affiche   mesuree   ecart de la mesure   IC 95 % rapporte")
for b in balles
    z = derive_site(b)
    e = b.mesure / z - 1
    pc(x) = round(Int, 100x)                 # entier : pas de « -0 % » sur 10,1 contre 10,12
    @printf("   %-26s  %5.2f     %5.1f        %+4d %%           %+4d a %+4d %%\n",
            b.nom, z, b.mesure, pc(e), pc(b.ic[1] / z - 1), pc(b.ic[2] / z - 1))
    abs(e) <= SPIN_DRIFT_UNCERTAINTY ||
        error("$(b.nom) : la mesure sort de la marge du calculateur, SPIN_DRIFT_UNCERTAINTY est a revoir")
end

# ---------------------------------------------------------------------------
# 5. UNE TROISIEME DERIVE MESUREE : LA TABLE DE 1911
# War Department, Description and Rules for the Management of the U.S. Rifle,
# Caliber .30, Model of 1903 (1911), heberge dans la bibliotheque du site.
# p. 64 : derive totale de la balle M1906 (150 gr, culot plat, 2700 fps, pas de
# 1:10 a droite), « determined by experimental firings, up to 2,000 yards ».
# Elle comprend « a slight lateral jump to the left » : on la prend donc comme
# Litz, depuis le zero a 100 yd, ce qui retire tout terme lineaire en portee.
# Whelen (Small Arms Design and Ballistics, vol. 2, 1946, p. 81) precise la
# methode : deux fusils, pas a droite et pas a gauche, tires ensemble.
# p. 59 : table de tir a C = 0,3894075 (Ingalls, « determined experimentally at
# Frankford Arsenal »), temps de vol CALCULES ; celui de 400 yd est une coquille
# (.693 entre .384 et .709). L'air de ces tables : 2/3 sature, densite 1,000 a
# 60 F et 30 inHg (table I, p. 55) ; on essaie aussi 59 F, 29,53 inHg.
# La longueur de la balle n'est publiee nulle part ou l'on ait cherche : 1,10 a
# 1,16 po d'apres sa masse (150 gr, noyau plomb-etain, chemise de cupronickel)
# et une ogive tangente de 7 calibres, celle que Hatcher donne a la M1 et a la
# M2 en la disant presque identique a celle de 1906. Sur Sg, cela fait +-8 % ;
# sur la derive, +-4 %.
const T1911_TOF = Dict(100 => 0.116, 300 => 0.384, 500 => 0.709, 600 => 0.899, 700 => 1.108,
                       800 => 1.340, 900 => 1.593, 1000 => 1.864, 1200 => 2.458, 1400 => 3.108,
                       1600 => 3.813, 1800 => 4.572, 2000 => 5.394)
const T1911_TOT = Dict(100 => -0.26, 300 => -0.45, 500 => 0.0, 600 => 0.55, 700 => 2.0,
                       800 => 4.5, 900 => 8.2, 1000 => 13.0, 1200 => 29.3, 1400 => 50.7,
                       1600 => 74.8, 1800 => 107.0, 2000 => 148.5)      # po, + a droite
depuis100(x) = T1911_TOT[x] - x / 100 * T1911_TOT[100]
function m1906(L, T, P)
    p = ShotParameters(mass_grains = 150.0, caliber_in = 0.308, bc = 0.3894, drag_model = :G1,
                       muzzle_vel_fps = 2700.0, temp_F = T, pressure_inhg = P, humidity_pct = 67.0,
                       twist_in = 10.0, bullet_length_in = L, enable_coriolis = false,
                       target_range_yd = 2100.0)
    tr = solve_trajectory(p)
    function a(x, champ)
        i = findfirst(pt -> pt.range_m >= x, tr)
        u, w = tr[i - 1], tr[i]
        return getfield(u, champ) + (x - u.range_m) / (w.range_m - u.range_m) *
                                    (getfield(w, champ) - getfield(u, champ))
    end
    return (sg = miller_sg(p), tof = a(1000YD, :time),
            z = (a(1000YD, :spin_drift_m) - 10a(100YD, :spin_drift_m)) / IN, mach = x -> a(x, :mach))
end
mesure1911 = depuis100(1000)
@printf("\n5. LA TABLE DE 1911 (balle M1906, culot plat) : %.1f po depuis le zero a 100 yd\n\n", mesure1911)
println("   longueur   air              Sg     t(1000 yd)   affiche   ecart de la table")
ecarts1911 = Float64[]
for L in (1.10, 1.13, 1.16), (T, P) in ((60.0, 30.0), (59.0, 29.53))
    r = m1906(L, T, P)
    e = mesure1911 / r.z - 1
    push!(ecarts1911, e)
    @printf("   %.2f po    %2.0f F %5.2f inHg   %.2f   %.3f s      %5.2f     %+4d %%\n",
            L, T, P, r.sg, r.tof, r.z, round(Int, 100e))
    abs(r.tof / T1911_TOF[1000] - 1) < 0.01 ||
        error("le solveur ne retrouve plus le temps de vol de la table de 1911 (1,864 s)")
end
maximum(abs, ecarts1911) <= SPIN_DRIFT_UNCERTAINTY ||
    error("table de 1911 : la mesure sort de la marge du calculateur, SPIN_DRIFT_UNCERTAINTY est a revoir")
# Au-dela de 1000 yd, la balle est subsonique. La formule sur les temps de vol
# CALCULES de la table ; information seulement (voir la lecture, point 6).
sg13 = m1906(1.13, 60.0, 30.0)
println("\n   la meme comparaison a toutes les portees (Sg $(round(sg13.sg, digits = 2)), temps de vol de la table)")
println("   portee   Mach   table   formule   rapport")
for x in (500, 700, 800, 900, 1000, 1200, 1400, 1600, 1800, 2000)
    f = spin_drift_inches(T1911_TOF[x], sg13.sg) - x / 100 * spin_drift_inches(T1911_TOF[100], sg13.sg)
    @printf("   %5d   %.2f   %6.1f   %6.1f     %.2f\n", x, sg13.mach(x * YD), depuis100(x), f, depuis100(x) / f)
end

println("""

  ─────────────────────────────────────────────────────────────────────────────
  LECTURE

  1. LE CALCUL EST JUSTE.  Sur le .308 de McCoy et ses coefficients mesures,
     il rend les 9,3 po publies (le 6-DOF de la bibliotheque, 9,25). IntLift a
     la place des coefficients mesures en perd 7 %.

  2. SUR LES DEUX SEULES DERIVES MESUREES, IL NE FAIT PAS MIEUX QUE LA FORMULE.
     Il passe sous la 175 gr (-26 a -9 %, la formule a -9 %) et au-dessus de la
     185 gr (+8 a +29 %, la formule a +31 %). La forme de l'ogive, que Berger
     ne publie pas, deplace a elle seule le resultat de 16 a 18 % ; recaler
     C_Ma sur Miller resserre la fourchette sans la recentrer.

  3. IL NE RETROUVE PAS CE QUI SEPARE LES DEUX BALLES.  Rapport des derives
     185/175 mesure : 0,59. Formule : 0,85. 4-DOF : 0,84 a 0,86, la meme chose.
     Ce qui distingue ces deux balles en vol n'est ni dans Sg, ni dans ce
     qu'IntLift et bullet_inertia tirent de leurs cotes.

  4. LE 4-DOF OPERATIONNEL NE S'Y FIE PAS NON PLUS.  L'AOP-4355 (tableau A-2)
     cale la derive sur les tirs d'essai par un facteur de portance f_L. Un C_La
     a priori n'est pas ce qui fait la qualite de ses derives.

  5. LE CALCULATEUR TIENT LES DEUX MESURES DANS SA MARGE.  Il affiche 10,1 et
     8,8 po ; les balles ont derive de 13 % de plus et de 24 % de moins. C'est
     la base mesuree des +-25 % qu'il imprime en tete de sa colonne de derive
     gyroscopique. Le bas de l'IC du second tir (-32 %) en sort : deux mesures
     ne donnent pas d'intervalle de confiance, seulement l'etendue des ecarts.

  6. LA TABLE DE 1911 TOMBE DANS LA MARGE A 1000 YD, PAS AU-DELA.  La balle
     M1906, a culot plat, a derive de 15,6 po depuis le zero a 100 yd ; le
     calculateur en affiche 13,1 a 14,2 selon la longueur qu'on lui prete :
     la table est 10 a 19 % au-dessus (12 % sur le temps de vol de 1,9 s des
     tirs de 1922, Whelen, annexe 8, pour une balle de 1,13 po). C'est la
     troisieme derive mesuree : deux au-dessus de la formule, une au-dessous,
     toutes dans les +-25 %.
     Au-dela de 1000 yd, la balle est subsonique et la table depasse la
     formule de 40 a 55 %. Les temps de vol y sont calcules a C constant, et
     les tirs de 1922 trouvent la balle plus lente que la table de 1911
     (989 fps a 1000 yd au lieu de 1068) : une part de l'ecart tient au temps
     de vol, et la marge n'est pas etablie en vol subsonique.
     Avant 900 yd, la table passe sous la formule, mais sur 1 a 4 po dont
     l'essentiel est la correction du saut lateral (5 x 0,26 po a 500 yd) :
     ce n'est pas lisible.

  ─────────────────────────────────────────────────────────────────────────────
  CE QUE CET ESSAI NE DIT PAS

  - Deux balles ne departagent pas deux modeles : ce sont deux points de
    controle, avec chacun un intervalle de confiance de +-10 a 11 %.
  - Il ne dit pas que la theorie est fausse : avec des coefficients MESURES
    elle tient a 1 % (section 1). Il dit que les coefficients ESTIMES ne
    suffisent pas a battre une correlation.
  - Il ne vaut que pour des balles de match .308 a Sg 1,9-2,3. Il ne dit rien
    des tracantes ni des balles sur-stabilisees, ou la forme en (Sg + 1,2)
    decroche (validation_litz_domaine.jl).
""")
