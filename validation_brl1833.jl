# Quatrieme controle de la derive gyroscopique : la balle ordinaire M80 et la
# tracante M62 de 7,62 mm OTAN, sur les coefficients que le BRL en a mesures.
#
# LA QUESTION. Sur les quatre 5,56 mm du BRL-MR-3476 (validation_litz_domaine.jl,
# section 2), la theorie du premier ordre fait deriver les deux balles
# ordinaires 17 % de moins que la formule de Litz, et la tracante L110 35 % de
# plus. Une tracante a son centre de gravite recule, ce que S_g ne voit pas.
# L'anomalie se retrouve-t-elle sur une autre tracante, d'un autre calibre ?
#
# LA SOURCE. Piddington, "Aerodynamic Characteristics of the 7.62 mm NATO
# Ammunition M-59, M-80, M-61, M-62", BRL-MR-1833 (mars 1967), heberge dans
# la bibliotheque du site (domaine public, oeuvre du gouvernement federal).
# Couloir de tir aerodynamique du BRL, fusil M14 au pas de 1:12, 2850 ft/s
# (p. 12). Table II (p. 13-17) : Mach, incidence, C_D, C_Ma, C_Na par coup,
# lus en image le 2026-12-10, chaque ligne controlee par la position du centre
# de gravite qu'elle implique (CP_N - C_Ma d / C_Na redonne le CG de la
# table I a 0,01 po pres). Table I (p. 11), scan tres pale :
#   - M80 : 9,446 g, 1,108 po, Ix lu ".08?8" g.po2, soit 0,088 +- 0,002 ;
#     Iy ILLISIBLE, estime a 0,59 g.po2 par les facteurs de stabilite du
#     rapport lui-meme (fig. A-7 : s = 2,25 a 2850 ft/s) -- il n'entre que
#     dans S_g, pas dans la derive ;
#   - M62 : 9,035 g, 1,322 po, Ix 0,0918, Iy 0,725 g.po2.
# Le rapport donne C_Na, pas C_La : C_La = C_Na - C_D0. Pour la M80, C_D0 est
# le C_D du coup ramene a incidence nulle avec la trainee d'incidence du
# rapport (6,0 /rad2 jusqu'a 8 deg, p. 20). Pour la M62, la trainee depend du
# traceur (p. 20-21) : courbe haute (traceur eteint) jusqu'a 65 ft, courbe
# basse (traceur allume) jusqu'a environ 1,5 s, courbe haute ensuite -- les
# deux courbes de la fig. A-2 (p. 28), numerisees.
# NI L'UN NI L'AUTRE NE MESURE C_lp : la valeur de service -0,010 est prise
# pour les deux, comme pour les 5,56 mm. Facteur commun, sans effet sur le
# rapport des deux balles.

include(joinpath(@__DIR__, "src", "CompetitionBallistics.jl"))
using Printf
import .CompetitionBallistics.SixDOF: initial_spin_rate
import .CompetitionBallistics.DragModels: interp_table
import .CompetitionBallistics.BallisticUtils: miller_stability
import .CompetitionBallistics.ExteriorBallistics: spin_drift_inches

const G   = 9.80665
const RHO = 1.225
const A_S = 340.3
const D   = 0.308 * 0.0254
const GPO2 = 6.4516e-7                          # 1 g.po2 en kg.m2

# Table II, M80 : Mach, C_Ma, C_Na, C_D0 (ramene a incidence nulle), incidence efficace (deg).
# Coups 6528/6740 decoupes en troncons par le rapport ; lignes sans C_Ma retirees.
const M80 = [
    2.769 1.74 2.50 0.278 3.2;  2.744 1.80 2.60 0.280 4.0;  2.516 1.80 2.70 0.293 5.6
    2.464 1.77 2.80 0.281 5.2;  2.448 1.81 2.60 0.289 0.6;  2.445 1.79 2.00 0.293 0.6
    2.410 1.86 3.00 0.298 7.1;  1.943 1.94 2.80 0.348 3.5;  1.867 1.87 2.60 0.346 2.3
    1.695 1.95 2.80 0.369 4.6;  1.615 1.92 2.60 0.382 3.1;  1.402 1.97 2.70 0.408 4.1
    1.378 1.98 2.50 0.407 4.6;  1.330 2.04 2.60 0.411 5.7;  1.295 2.03 2.40 0.421 3.6
    1.001 2.11 2.40 0.423 5.4;  0.954 2.44 2.50 0.272 4.8;  0.637 2.11 1.91 0.133 5.7
    0.635 2.14 1.81 0.120 7.0;  0.594 2.13 1.65 0.130 2.8]
# Table II, M62 : Mach, C_Ma, C_Na (pas de C_D0 par coup : le traceur le change en vol).
const M62 = [
    2.849 1.54 2.70;  2.823 1.52 2.80;  2.510 1.54 3.10;  2.497 1.52 3.00
    1.854 1.68 3.20;  1.731 1.81 3.10;  1.423 1.94 2.80;  1.368 1.90 2.90
    0.917 2.06 2.70]
# Fig. A-2, numerisee : Mach, C_D0 traceur eteint ; Mach, C_D0 traceur allume.
const M62_ETEINT = [0.90 0.404; 0.95 0.466; 1.00 0.519; 1.05 0.565; 1.10 0.594; 1.15 0.593
                    1.20 0.579; 1.30 0.548; 1.40 0.525; 1.50 0.503; 1.60 0.483; 1.70 0.465
                    1.80 0.447; 1.90 0.432; 2.00 0.417; 2.10 0.403; 2.20 0.389; 2.30 0.375
                    2.40 0.362; 2.50 0.349; 2.60 0.337; 2.70 0.325; 2.80 0.315; 2.90 0.303
                    3.00 0.292; 3.05 0.287]
const M62_ALLUME = [1.15 0.282; 1.30 0.295; 1.40 0.299; 1.50 0.299; 1.60 0.295; 1.70 0.287
                    1.80 0.275; 1.85 0.267; 1.95 0.253; 2.05 0.242; 2.15 0.233; 2.25 0.223
                    2.30 0.220; 2.40 0.213; 2.50 0.207; 2.60 0.201; 2.70 0.194; 2.80 0.189
                    2.90 0.184; 2.95 0.182; 3.05 0.178]

"""Courbe en Mach d'une colonne : coups a moins de `tol` en Mach moyennes."""
function courbe(rows, col; filtre = r -> true, tol = 0.06)
    pts = sort([(r[1], r[col]) for r in eachrow(rows) if filtre(r)], by = first)
    g = Vector{Vector{Tuple{Float64,Float64}}}()
    for p in pts
        (!isempty(g) && p[1] - g[end][end][1] < tol) ? push!(g[end], p) : push!(g, [p])
    end
    return hcat([sum(first, x) / length(x) for x in g], [sum(last, x) / length(x) for x in g])
end

struct Balle
    nom::String
    m::Float64; L::Float64; Ix::Float64; Iy::Float64
    cma::Matrix{Float64}
    cna::Matrix{Float64}
    cd0::Function            # (Mach, t) -> C_D0
end

# C_Na des coups a moins de 1 deg d'incidence ecarte (6158, 6159) : mal determine
# a si faible incidence (2,0 et 2,6 au meme Mach), comme le dit la dispersion.
const B80 = Balle("M80 (ordinaire)", 9.446e-3, 1.108 * 0.0254, 0.088GPO2, 0.59GPO2,
                  courbe(M80, 2), courbe(M80, 3; filtre = r -> r[5] >= 1.0),
                  let c = courbe(M80, 4); (M, t) -> interp_table(c, M) end)
const B62 = Balle("M62 (tracante)", 9.035e-3, 1.322 * 0.0254, 0.0918GPO2, 0.725GPO2,
                  courbe(M62, 2), courbe(M62, 3),
                  (M, t) -> (t > 65 * 0.3048 / 868.7 && t < 1.5 && M >= 1.15) ?
                            interp_table(M62_ALLUME, M) : interp_table(M62_ETEINT, M))

"""Derive par l'angle de repos (theorie du premier ordre, McCoy ch. 12), comme
`derive_repos` de validation_litz_domaine.jl. Rend (derive_m, t, Mach final)."""
function derive(b::Balle, v0, twist_m, portee_m; clp = -0.010)
    S = pi * D^2 / 4
    p = initial_spin_rate(v0, twist_m)
    x = z = vz = t = 0.0; v = v0; dt = 2e-5
    while x < portee_m && t < 6.0
        M = v / A_S
        cd = b.cd0(M, t)
        cla = interp_table(b.cna, M) - cd
        v  -= (RHO * S * cd * v^2 / (2b.m)) * dt
        p  += (RHO * S * D^2 * v * clp / (2b.Ix)) * p * dt
        aR  = 2b.Ix * p * G / (RHO * S * D * v^3 * interp_table(b.cma, M))
        az  = (RHO * S * cla * v^2 / (2b.m)) * aR - (RHO * S * cd * v / (2b.m)) * vz
        vz += az * dt; z += vz * dt; x += v * dt; t += dt
    end
    return z, t, v / A_S
end

sg_vrai(b, v0, tw) = (p = initial_spin_rate(v0, tw);
                      b.Ix^2 * p^2 / (2 * RHO * b.Iy * (pi * D^2 / 4) * D * v0^2 * interp_table(b.cma, v0 / A_S)))
sg_miller(b, v0, tw) = miller_stability(mass_gr = b.m / 0.0647989e-3, caliber_in = 0.308,
                                        bullet_length_in = b.L / 0.0254, twist_in = tw / 0.0254,
                                        muzzle_vel_fps = v0 / 0.3048)
litz_m(t, sg) = 0.0254 * 1.25 * (sg + 1.2) * t^1.83
site_m(t, sg) = 0.0254 * spin_drift_inches(t, sg, 1)

const V0 = 2850 * 0.3048
const TW = 12 * 0.0254
println("Derive gyroscopique, 7,62 mm OTAN (BRL-MR-1833), M14 1:12, 2850 ft/s, air OACI")
resultats = Dict{Tuple{String,Float64},Any}()
for portee in (600.0, 800.0)
    @printf("\n  a %.0f m\n", portee)
    println("    balle              Sg vrai  Sg Miller   t (s)  Mach  theorie   Litz(Sg vrai)  rapport  site(Miller)  rapport")
    for b in (B80, B62)
        z, t, Mf = derive(b, V0, TW, portee)
        sv, sm = sg_vrai(b, V0, TW), sg_miller(b, V0, TW)
        zl, zs = litz_m(t, sv), site_m(t, sm)
        @printf("    %-17s  %5.2f    %5.2f     %5.3f  %4.2f  %5.1f cm    %5.1f cm       %5.2f    %5.1f cm      %5.2f\n",
                b.nom, sv, sm, t, Mf, 100z, 100zl, zl / z, 100zs, zs / z)
        resultats[(b.nom, portee)] = (z = z, t = t, zl = zl, zs = zs, sv = sv)
    end
end

# Le controle : la tracante derive-t-elle plus que la formule ne le dit, et plus
# que la balle ordinaire au meme Sg ?
r80, r62 = resultats[("M80 (ordinaire)", 600.0)], resultats[("M62 (tracante)", 600.0)]
k80, k62 = r80.zl / r80.z, r62.zl / r62.z
@printf("\n  a 600 m : Litz / theorie = %.2f (M80), %.2f (M62) ; la tracante derive %+.0f %% par rapport a la M80,\n",
        k80, k62, 100 * (r62.z / r80.z - 1))
@printf("  pour des Sg vrais de %.2f et %.2f, quand Litz, au Sg vrai, lui donne %+.0f %%.\n",
        r80.sv, r62.sv, 100 * (r62.zl / r80.zl - 1))
@printf("  Le site, au Sg de Miller (%.2f pour la M62), lui donne %.0f %% de la derive calculee.\n",
        sg_miller(B62, V0, TW), 100 * r62.zs / r62.z)
k62 < k80 * 0.85 || error("BRL-MR-1833 : la tracante ne se distingue plus de la balle ordinaire")
r62.zs / r62.z < 0.7 || error("BRL-MR-1833 : le Sg de Miller ne trompe plus le site sur la tracante")

# Sensibilite aux lectures douteuses : Ix de la M80 +-0,002 g.po2 (la derive lui
# est proportionnelle) ; Iy n'entre que dans Sg.
for ix in (0.086, 0.090)
    b = Balle(B80.nom, B80.m, B80.L, ix * GPO2, B80.Iy, B80.cma, B80.cna, B80.cd0)
    z, _, _ = derive(b, V0, TW, 600.0)
    @printf("  M80 avec Ix = %.3f g.po2 : %.1f cm a 600 m (%+.1f %%)\n", ix, 100z, 100 * (z / r80.z - 1))
end

println("""

  LECTURE
  1. L'ANOMALIE DE LA TRACANTE SE RETROUVE.  Comme la L110 en 5,56 mm
     (Litz / theorie 0,74), la tracante M62 derive bien plus que la balle
     ordinaire de meme calibre, au meme pas et a la meme vitesse, pour un Sg
     vrai a peine different : 28 % de plus a 600 m, quand la formule de Litz
     lui en donne 11 % de moins ; Litz / theorie 0,78. La derive va comme
     Ix C_La / (m C_Ma) : le centre de gravite de la M62 est plus pres du
     centre de poussee (0,55 calibre contre 0,66), d'ou un C_Ma plus faible
     (1,5 contre 1,8) et un rapport C_La / C_Ma plus fort (1,8 contre 1,4).
     Sg, qui va comme Ix^2 / (Iy C_Ma), ne le voit presque pas.
  2. LE SITE LA SOUS-ESTIME DE MOITIE.  La regle de Miller suppose une balle
     a noyau de plomb ; la tracante, longue et legere (composition du
     traceur), recoit un Sg de 1,14 au lieu de 2,26, et la formule du site,
     en racine de Sg, la moitie de la derive calculee. La L110 avait echappe
     a ce piege faute de longueur publiee.
  3. LA BALLE ORDINAIRE SUIT LES AUTRES.  La M80 se place, comme les SS109,
     M855 et le 168 gr de McCoy, sous la formule de Litz (1,13 contre 1,20 et
     1,24) ; la formule du site, au Sg de Miller, la retrouve a 5 % pres. C'est
     le premier ordre sur coefficients de couloir ; les tirs de Litz et la
     table de 1911 sont, eux, au-dessus (manuel, Spin Drift).
  4. RESERVES.  Ix de la M80 est lu a +-0,002 g.po2 (+-2,5 % sur la derive),
     son Iy est estime ; C_lp n'est pas mesure ; la trainee de la M62 suit
     des courbes numerisees, et ni sa perte de masse ni le deplacement de son
     centre de gravite pendant la combustion ne sont donnes. La comparaison
     des deux balles, qui partagent C_lp et l'air, en depend peu.
""")
