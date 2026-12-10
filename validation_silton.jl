# La M855 remesuree : Silton & Howell, ARL-TR-5182 (2010), contre les
# coefficients du BRL-MR-3476 (McCoy, 1985) que le 6-DOF du depot emploie.
#
# POURQUOI. Le 6-DOF de la M855 (brl3476_aero, brl3476_shot) repose sur un seul
# jeu de mesures, un coup par Mach, sans amortissement du roulis : C_lp y est
# la valeur de service -0,010. Silton et Howell ont refait la M855 en couloir
# (lot R011, Aerodynamics Experimental Facility de l'ARL, 38 coups, M16A2 au pas
# de 1:7, charges reduites), avec des goupilles de roulis : c'est la seule
# mesure de C_lp trouvee pour cette balle. Rapport heberge dans la bibliotheque
# du site (Approved for public release).
#
# CONVENTION. ARFDAS norme Magnus, amortissements et roulis par pd/2V
# (rapport, p. 31 imprimee) : la table 8 (p. 20) est divisee par deux ici pour
# passer a la convention pd/V de McCoy et du depot. C_La = C_Na - C_X0. C_Ma au
# lacet du groupe : C_Ma0 + C_Ma3 delta^2 (delta^2 en rad^2, eq. 3).
# Table 1 (p. 3) et table 8 lues sur la couche texte du PDF, natif, le 2026-12-10.
#
# CE QUE CE FICHIER NE FAIT PAS. Il ne remplace pas les coefficients du depot :
# le 6-DOF a ete valide sur eux (manuel, Model Comparison), et deux campagnes ne
# disent pas laquelle est juste. Il mesure l'ecart et ce qu'il change.

include(joinpath(@__DIR__, "src", "CompetitionBallistics.jl"))
using Printf
import .CompetitionBallistics.SixDOF: brl3476_aero, brl3476_shot, BRL3476_PHYSICAL, solve_6dof,
       AeroCoefficients6DOF, ShotParameters6DOF
import .CompetitionBallistics.DragModels: interp_table

# Table 8 (p. 20), groupes de coups. Colonnes : Mach, delta^2 (deg^2), C_X0, C_Na,
# C_Ma0, C_Ma3, puis EN pd/2V : C_npa0, C_mq+C_ma., C_lp.
const T8 = [2.62  2.97 0.29 2.93 2.45 -3.00  0.32 -15.74 -0.026
            2.46  6.10 0.33 2.89 2.53 -4.00  0.19 -11.82 -0.026
            2.23  6.13 0.32 2.92 2.54 -4.98  0.02 -11.43 -0.025
            1.68 28.08 0.38 2.97 2.71 -1.98  0.07 -11.97 -0.028
            1.47 13.29 0.40 2.87 2.76 -1.63 -0.20 -10.21 -0.030
            1.18 13.04 0.45 2.72 2.81 11.77 -0.82  -8.54 -0.026]
cma_groupe(r) = r[5] + r[6] * deg2rad(1.0)^2 * r[2]

println("M855 : Silton & Howell (ARL-TR-5182) contre BRL-MR-3476 (brl3476_aero)\n")
q = BRL3476_PHYSICAL[:m855]
@printf("  masse %.2f / %.2f g ; Ix %.4f / %.4f ; Iy %.3f / %.3f g.cm2 ; longueur %.3f / %.2f cal\n\n",
        4.04, q.mass_g, 0.1416, q.Ix, 1.138, q.Iy, 23.057 / 5.69, q.len_cal)

a = brl3476_aero(:m855)
c(x, M) = x isa Function ? (applicable(x, 1.0, 1.0) ? x(M, 0.0) : x(M)) : x
println("   Mach    C_D0             C_La             C_Ma             C_Mq+C_Ma.        C_lp")
println("           ARL   BRL        ARL   BRL        ARL   BRL        ARL    BRL        ARL     BRL")
ecarts = Dict(:cd0 => Float64[], :cla => Float64[], :cma => Float64[])
for r in eachrow(T8)
    M = r[1]
    cd0, cla, cma = a.Cd0_func(M), c(a.CNa, M) - a.Cd0_func(M), c(a.CMa, M)
    @printf("   %.2f   %.3f %.3f      %.2f  %.2f       %.2f  %.2f       %5.2f  %5.2f      %.4f %.4f\n",
            M, r[3], cd0, r[4] - r[3], cla, cma_groupe(r), cma, r[8] / 2, c(a.CMq_CMad, M), r[9] / 2, c(a.Clp, M))
    push!(ecarts[:cd0], cd0 / r[3] - 1); push!(ecarts[:cla], cla / (r[4] - r[3]) - 1)
    push!(ecarts[:cma], cma / cma_groupe(r) - 1)
end
for (k, nom) in ((:cd0, "C_D0"), (:cla, "C_La"), (:cma, "C_Ma"))
    @printf("  %s : BRL / ARL de %+.1f a %+.1f %%\n", nom, 100minimum(ecarts[k]), 100maximum(ecarts[k]))
end
maximum(abs, ecarts[:cma]) <= 0.03 || error("Silton : C_Ma ne concorde plus a 3 %")
maximum(abs, ecarts[:cla]) <= 0.06 || error("Silton : C_La ne concorde plus a 6 %")
clp_arl = sum(T8[:, 9]) / 2 / size(T8, 1)
@printf("  C_lp mesure : %.4f en moyenne (%.4f a %.4f) ; le depot prend %.3f\n",
        clp_arl, maximum(T8[:, 9]) / 2, minimum(T8[:, 9]) / 2, c(a.Clp, 2.0))

# Ce que l'ecart change dans le 6-DOF : la M855 du depot a 2920 fps (Mach 2,62,
# le haut de la plage de Silton), 1:7, tiree au meme angle, jusqu'a 500 m.
function avec(x; kw...)
    T = typeof(x)
    nt = NamedTuple{fieldnames(T)}(Tuple(getfield(x, f) for f in fieldnames(T)))
    return T(; merge(nt, (; kw...))...)
end
function yz(res, x)
    i = findfirst(s -> s.x >= x, res)
    s0, s1 = res[i-1], res[i]
    f = (x - s0.x) / (s1.x - s0.x)
    return (s0.y + f * (s1.y - s0.y), s0.z + f * (s1.z - s0.z))
end
base = brl3476_shot(:m855; muzzle_vel_fps = 2.62 * 340.3 / 0.3048, zero_range_yd = 100.0,
                    target_range_yd = 560.0, record_every = 10)
th = rad2deg(atan(solve_6dof(base)[1].v, solve_6dof(base)[1].u))
tire(aero) = solve_6dof(avec(base; aero = aero, launch_angle_deg = th))
arl = AeroCoefficients6DOF(
    Cd0_func = M -> interp_table(T8[end:-1:1, [1, 3]], M),
    CNa      = M -> interp_table(T8[end:-1:1, [1, 4]], M),
    CMa      = M -> interp_table(hcat(T8[end:-1:1, 1], [cma_groupe(r) for r in eachrow(T8[end:-1:1, :])]), M),
    CMpa     = M -> interp_table(T8[end:-1:1, [1, 7]], M) / 2,
    CMq_CMad = M -> interp_table(T8[end:-1:1, [1, 8]], M) / 2,
    Clp      = M -> interp_table(T8[end:-1:1, [1, 9]], M) / 2,
    provenance = :measured)
cas = [("BRL-MR-3476 (depot)", a), ("BRL-MR-3476, C_lp de l'ARL", avec(a; Clp = clp_arl)), ("ARL-TR-5182 complet", arl)]
res = [(n, tire(x)) for (n, x) in cas]
println("\n  6-DOF, M855 a 2920 fps, 1:7, zero a 100 yd sans changer l'angle (mm)")
println("    jeu                              300 m : chute  derive     500 m : chute  derive")
y0 = Dict(x => yz(res[1][2], x) for x in (300.0, 500.0))
for (n, r) in res
    a3, a5 = yz(r, 300.0), yz(r, 500.0)
    @printf("    %-30s   %+8.1f  %6.1f         %+8.1f  %6.1f\n", n, 1000a3[1], 1000a3[2], 1000a5[1], 1000a5[2])
end
dclp = yz(res[2][2], 500.0)[2] / yz(res[1][2], 500.0)[2] - 1
dall = yz(res[3][2], 500.0)[2] / yz(res[1][2], 500.0)[2] - 1
dy = 1000 * (yz(res[3][2], 500.0)[1] - yz(res[1][2], 500.0)[1])
@printf("\n  a 500 m : derive %+.1f %% avec le C_lp mesure, %+.1f %% avec tout le jeu de l'ARL ; chute %+.0f mm\n",
        100dclp, 100dall, dy)
-0.10 < dclp < 0 || error("Silton : l'effet du C_lp mesure sur la derive sort de 0 a -10 %")

println("""

  LECTURE
  1. LES MOMENTS CONCORDENT.  C_Ma a 2,5 % pres et C_La a 5 % pres, d'une
     campagne a l'autre, 25 ans apres, sur un autre lot : ce sont eux qui
     fixent la stabilite et la derive, et c'est ce que le 6-DOF du depot a
     de plus sur.
  2. LA TRAINEE ET L'AMORTISSEMENT DIFFERENT.  Le C_D0 du depot est de 5 a
     8 % au-dessus de celui de l'ARL a cinq Mach sur six (2,5 % dessous a
     Mach 2,46). Silton juge pourtant ses valeurs d'accord avec celles de
     McCoy (p. 20), l'ecart venant de la trainee d'incidence, que C_D contient
     et C_X0 non : le depot la retire avec 3,5 /rad2, l'ARL mesure de 2,3 a
     4,4. A 500 m, le jeu de l'ARL tire 5 cm plus haut. L'amortissement en
     tangage differe de 34 % a Mach 2,62 et diverge sous Mach 1,9, ou le
     depot interpole vers le seul coup transsonique du BRL.
  3. C_lp : -0,013 MESURE CONTRE -0,010 DE SERVICE.  Le roulis s'amortit plus
     vite et la derive gyroscopique baisse, de 1,2 % a 500 m ; tout le jeu de
     l'ARL la baisse de 2,2 %. C'est loin de la marge de +-25 % : la valeur de
     service peut rester, et le 6-DOF n'a pas besoin d'un second jeu de M855.
""")
