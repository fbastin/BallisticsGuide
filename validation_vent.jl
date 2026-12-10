# Le vent du solveur 3-DOF, contre ce qu'on en a publie : le vent par zones
# (ajoute le 2026-12-10) sur l'exemple de McCoy, et la colonne de vent de la
# table de 1911.
#
# 1. McCOY, "The Effect of Wind on Flat-Fire Trajectories", BRL-R-1900 (1976),
#    heberge dans la bibliotheque du site. La deviation est lineaire en vent
#    traversier : l'effet d'un vent qui change le long du parcours est la somme
#    des effets de chaque troncon, chacun pesant le retard qu'il ajoute
#    (p. 14, eq. 21). Son exemple (p. 17, table 3, lue en image) : la balle
#    M80 de 7,62 mm a 839,6 m/s, sous deux vents traversiers lineaires, l'un
#    nul a la bouche et de 10 m/s a la cible, l'autre l'inverse. Son
#    integration numerique donne 4,022 et 5,657 m a 1000 m ; un vent constant
#    de 5 m/s, de meme moyenne, en donne 4,839 (p. 12, table 2). Ses temps de
#    vol et vitesses sans vent figurent dans la table 3 ; chacun a ete recoupe
#    par la colonne de retard de la meme table.
#    Notre trainee n'est pas celle de McCoy (il integre les coefficients de la
#    M80) : on prend le CB G7 qui redonne son temps de vol a 1000 m, et on
#    montre ce qu'il fait des vitesses intermediaires.
#
# 2. LA TABLE DE 1911 (Description and Rules for the Management of the U.S.
#    Rifle, Caliber .30, Model of 1903, revision du 17 octobre 1911, hebergee).
#    P. 64, colonne 5 : "Deviation at target produced by a 1-mile wind normal to
#    the plane of fire", 0,1 a 93,2 po de 100 a 2850 yd, sous la phrase "This
#    drift and the deviations due to wind, given below, have been determined by
#    experimental firings, up to 2,000 yards". P. 65 : la table de vent a
#    10 mph en points de hausse, marquee "[Computed.]", en est la conversion
#    (2,67 points x 43,11 po a 1000 yd = 11,5 po par mph). Temps de vol : table
#    de tir p. 59, "computed", C = 0,3894075 ; ".693" a 400 yd est une coquille
#    et 400 yd est ecarte. Toutes ces valeurs ont ete lues en image.
#
# 3. LE SAUT VERTICAL DU AU VENT TRAVERSIER (ajoute le 2026-12-10). Theorie
#    lineaire de McCoy (Modern Exterior Ballistics, eq. 12.98, citee par
#    Boatright, arXiv 1205.2071, p. 33, eq. 41) : J = K (2 pi / n) (W / V0),
#    K = k_a^2 C_La / C_Ma. Le solveur point materiel ne connait ni k_a ni les
#    coefficients : il prend K = WIND_JUMP_KL / l, un ajustement A NOUS sur les
#    cinq balles dont le BRL a mesure les coefficients. Cette section recalcule K
#    sur ces cinq balles (BRL-MR-3733, tables 1 a 4, p. 50 a 53, pour les trois
#    7,62 mm de match ; BRL-MR-3476 par les donnees du depot pour les M855 et
#    SS109 ; le 168 gr de McCoy par ses tables du depot), et confronte la theorie
#    au 6-DOF du depot, qui integre le meme vent sur le 168 gr et la M855.
#
# 4. HORS DE CES CINQ BALLES (ajoute le 2026-12-10). Les autres balles dont le BRL
#    a mesure C_La et C_Ma, toutes lues en image :
#    - M80 et traçante M62 de 7,62 mm : Piddington, BRL-MR-1833 (1967), table II,
#      coups a moins de 0,15 du Mach de lancement (2850 ft/s), comme dans
#      validation_brl1833.jl ; C_La = C_Na - C_D0, le traceur pas encore allume ;
#    - .50 M33 et M8 : McCoy, BRL-MR-3810 (1990), tables 1 a 3, longueur 4,46 cal
#      (fig. 4), coups a moins de 5 deg d'incidence pres de Mach 2,64 (2950 ft/s,
#      la vitesse de son tableau de stabilite, p. 4). Coup 18923 : C_La 2,38 sur
#      l'image (2,30 dans le texte extrait) ;
#    - .22 LR Eley Tenex : McCoy, BRL-MR-3877 (1990), table 1, fig. 6 (2,06 cal),
#      fig. 24 et 28 (C_Ma 1,53 au lancement, sur le prolongement en tirets ;
#      C_La 2,00, la droite tracee). Surtout son etude de vent : le 6-DOF du BRL a
#      10 mph et 50 m (fig. 31) et la meme formule lineaire, son eq. (12) (fig. 34),
#      dont les points d'impact ont ete releves en pixels sur la page a 300 dpi
#      (axes gradues tous les 20 mm, environ 7,2 px par mm, lecture a +-0,3 mm).

include(joinpath(@__DIR__, "src", "CompetitionBallistics.jl"))
using Printf
import .CompetitionBallistics.ExteriorBallistics: ShotParameters, solve_trajectory,
       wind_jump_rad, WIND_JUMP_KL, WIND_JUMP_KMAX, WIND_JUMP_UNCERTAINTY
import .CompetitionBallistics.SixDOF: mccoy_308_168_shot, brl3476_shot, brl3476_aero, solve_6dof,
       ShotParameters6DOF, BRL3476_PHYSICAL, BRL3733_PHYSICAL, MCCOY_308_168_CLA, MCCOY_308_168_CMA0
import .CompetitionBallistics.DragModels: interp_table

const YD = 0.9144
const IN = 0.0254
const MPH = 0.44704

# ---------------------------------------------------------------------------
# 1. McCoy, BRL-R-1900, table 3 (p. 17) : trajectoire sans vent de la M80.
# ---------------------------------------------------------------------------
const MC_X  = collect(0.0:100.0:1000.0)                                    # m
const MC_VX = [839.60, 764.62, 693.03, 624.37, 558.40, 495.51, 436.24,
               381.12, 334.97, 309.27, 293.62]                              # m/s
const MC_T  = [0.0, 0.1248, 0.2622, 0.4142, 0.5835, 0.7736, 0.9887,
               1.2339, 1.5148, 1.8267, 2.1588]                              # s
const MC_CONSTANT_5MS = 4.839    # m, vent constant de 5 m/s (p. 12, table 2)
const MC_MONTANT      = 4.022    # m, 0 -> 10 m/s, solution numerique (p. 17)
const MC_DESCENDANT   = 5.657    # m, 10 -> 0 m/s, solution numerique (p. 17)
const MC_EQ21_MONTANT    = 4.030 # m, son eq. 21 par troncons de 100 m (p. 17)
const MC_EQ21_DESCENDANT = 5.648

m80(bc; zones = NTuple{3,Float64}[], w = 0.0) = ShotParameters(
    mass_grains = 147.0, caliber_in = 0.308, bc = bc, drag_model = :G7,
    muzzle_vel_fps = 839.60 / 0.3048, sight_height_in = 0.0, zero_range_yd = 100.0,
    temp_F = 59.0, pressure_inhg = 29.92, humidity_pct = 0.0,
    wind_speed_mph = w, wind_angle_deg = 90.0, wind_zones = zones,
    target_range_yd = 1150.0, enable_coriolis = false, enable_spin_drift = false)

# Valeur d'un champ a la distance x [m], interpolee entre les deux pas qui l'encadrent.
function a_distance(tr, x, champ)
    i = findfirst(pt -> pt.range_m >= x, tr)
    i == 1 && return getfield(tr[1], champ)
    a, b = tr[i-1], tr[i]
    f = (x - a.range_m) / (b.range_m - a.range_m)
    return getfield(a, champ) + f * (getfield(b, champ) - getfield(a, champ))
end

# CB G7 qui redonne le temps de vol de McCoy a 1000 m, par dichotomie.
function cb_ajuste()
    lo, hi = 0.15, 0.30
    for _ in 1:50
        bc = (lo + hi) / 2
        t = a_distance(solve_trajectory(m80(bc)), 1000.0, :time)
        t > MC_T[end] ? (lo = bc) : (hi = bc)
    end
    return (lo + hi) / 2
end

const BC = cb_ajuste()
const SANS_VENT = solve_trajectory(m80(BC))

println("=" ^ 78)
println("1. McCoy, BRL-R-1900 : la M80 sous vent variable")
println("=" ^ 78)
@printf("CB G7 qui redonne t(1000 m) = %.4f s : %.4f\n\n", MC_T[end], BC)
println("   x (m)   V McCoy   V nous    ecart    t McCoy   t nous")
for (k, x) in enumerate(MC_X)
    v = a_distance(SANS_VENT, x, :vx); t = a_distance(SANS_VENT, x, :time)
    @printf("  %5.0f   %7.2f   %7.2f   %+5.1f %%   %.4f    %.4f\n",
            x, MC_VX[k], v, 100 * (v / MC_VX[k] - 1), MC_T[k], t)
end

# Deviation a 1000 m sous un vent donne par zones (m, m/s), vent venant de la gauche.
zones_m(lims, vitesses) = [(isinf(l) ? Inf : l / YD, v / MPH, 90.0) for (l, v) in zip(lims, vitesses)]
deviation(zones) = a_distance(solve_trajectory(m80(BC; zones = zones)), 1000.0, :windage_m)

# Vents lineaires de McCoy, decoupes en N troncons a la vitesse du milieu de chacun.
function lineaire(N, montant::Bool)
    lims = [1000.0 * k / N for k in 1:N]; lims[end] = Inf
    v = [10.0 * (k - 0.5) / N for k in 1:N]
    return zones_m(lims, montant ? v : reverse(v))
end

const Z_CONST = deviation(zones_m([Inf], [5.0]))
const Z_MONT  = deviation(lineaire(200, true))
const Z_DESC  = deviation(lineaire(200, false))
const Z_MONT10 = deviation(lineaire(10, true))
const Z_DESC10 = deviation(lineaire(10, false))

# Eq. 21 de McCoy appliquee a NOTRE trajectoire sans vent : la somme, troncon par
# troncon, du vent par la variation du retard t(R) - t(X) - (R - X)/V(X).
function eq21(montant::Bool)
    R = 1000.0
    tR = a_distance(SANS_VENT, R, :time)
    retard(X) = tR - a_distance(SANS_VENT, X, :time) - (R - X) / a_distance(SANS_VENT, X, :vx)
    v = [10.0 * (k - 0.5) / 10 for k in 1:10]
    montant || reverse!(v)
    return sum(v[k] * (retard(100.0 * (k - 1)) - retard(100.0 * k)) for k in 1:10)
end
const Z21_MONT = eq21(true)
const Z21_DESC = eq21(false)

println()
println("  Deviation a 1000 m             McCoy     nous    ecart")
@printf("  vent constant 5 m/s            %.3f    %.3f   %+5.2f %%\n", MC_CONSTANT_5MS, Z_CONST, 100 * (Z_CONST / MC_CONSTANT_5MS - 1))
@printf("  lineaire 0 -> 10 m/s (num.)    %.3f    %.3f   %+5.2f %%   (200 zones de 5 m)\n", MC_MONTANT, Z_MONT, 100 * (Z_MONT / MC_MONTANT - 1))
@printf("  lineaire 10 -> 0 m/s (num.)    %.3f    %.3f   %+5.2f %%\n", MC_DESCENDANT, Z_DESC, 100 * (Z_DESC / MC_DESCENDANT - 1))
@printf("  par 100 m, montant (eq. 21)    %.3f    %.3f   %+5.2f %%   (10 zones)\n", MC_EQ21_MONTANT, Z_MONT10, 100 * (Z_MONT10 / MC_EQ21_MONTANT - 1))
@printf("  par 100 m, descendant (eq. 21) %.3f    %.3f   %+5.2f %%\n", MC_EQ21_DESCENDANT, Z_DESC10, 100 * (Z_DESC10 / MC_EQ21_DESCENDANT - 1))
println()
println("  Superposition sur notre propre trajectoire : zones integrees contre eq. 21")
@printf("  montant    %.4f contre %.4f   %+5.2f %%\n", Z_MONT10, Z21_MONT, 100 * (Z_MONT10 / Z21_MONT - 1))
@printf("  descendant %.4f contre %.4f   %+5.2f %%\n", Z_DESC10, Z21_DESC, 100 * (Z_DESC10 / Z21_DESC - 1))

# Ou le vent compte : part de chaque centaine de metres dans la deviation d'un vent
# constant (eq. 22 : le poids decroit vers la cible, nul a la cible).
println()
println("  Part de chaque troncon de 100 m dans la deviation d'un vent constant :")
parts = [deviation(zones_m([100.0 * k, Inf], [5.0, 0.0])) - deviation(zones_m([100.0 * (k - 1), Inf], [5.0, 0.0])) for k in 1:10]
println("  ", join([@sprintf("%3.0f-%4.0f m %4.1f %%", 100(k-1), 100k, 100 * parts[k] / Z_CONST) for k in 1:10], " | "))
@printf("  premiere moitie du parcours : %.0f %% de la deviation\n", 100 * sum(parts[1:5]) / Z_CONST)

# Gardes. Le vent constant et les vents lineaires a 1,5 % (notre trainee n'est pas
# celle de McCoy) ; la superposition sur notre propre trajectoire a 0,5 % (elle ne
# depend plus de la trainee, seulement de l'hypothese de tir tendu de McCoy).
for (nom, a, b, tol) in (("vent constant", Z_CONST, MC_CONSTANT_5MS, 0.015),
                         ("vent montant", Z_MONT, MC_MONTANT, 0.015),
                         ("vent descendant", Z_DESC, MC_DESCENDANT, 0.015),
                         ("superposition montante", Z_MONT10, Z21_MONT, 0.005),
                         ("superposition descendante", Z_DESC10, Z21_DESC, 0.005))
    abs(a / b - 1) <= tol || error("McCoy, $nom : $(round(a, digits=4)) contre $(round(b, digits=4))")
end

# ---------------------------------------------------------------------------
# 2. La table de 1911 : la colonne de vent est-elle une mesure ?
# ---------------------------------------------------------------------------
const T1911_TOF = Dict(100 => 0.116, 200 => 0.243, 300 => 0.384, 500 => 0.709, 600 => 0.899,
    700 => 1.108, 800 => 1.340, 900 => 1.593, 1000 => 1.864, 1100 => 2.153, 1200 => 2.458,
    1300 => 2.776, 1400 => 3.108, 1500 => 3.453, 1600 => 3.813, 1700 => 4.189, 1800 => 4.572,
    1900 => 4.977, 2000 => 5.394, 2100 => 5.827, 2200 => 6.277, 2300 => 6.744, 2400 => 7.182,
    2500 => 7.734, 2600 => 8.258, 2700 => 8.803, 2800 => 9.370)
const T1911_VENT = Dict(100 => 0.1, 200 => 0.3, 300 => 0.8, 500 => 2.4, 600 => 3.6,
    700 => 5.1, 800 => 6.9, 900 => 9.1, 1000 => 11.5, 1100 => 14.3, 1200 => 17.2,
    1300 => 20.4, 1400 => 23.8, 1500 => 27.4, 1600 => 31.2, 1700 => 35.2, 1800 => 39.4,
    1900 => 43.9, 2000 => 48.6, 2100 => 53.5, 2200 => 58.6, 2300 => 63.8, 2400 => 69.1,
    2500 => 74.6, 2600 => 80.0, 2700 => 84.5, 2800 => 90.3)          # po pour 1 mph

# Regle du retard (Didion) sur les temps de vol de la table : W (t - X/V0).
retard1911(x) = MPH / IN * (T1911_TOF[x] - x * YD / (2700 * 0.3048))

println()
println("=" ^ 78)
println("2. Table de 1911 : colonne de vent (1 mph) contre la regle du retard")
println("=" ^ 78)
m1906 = ShotParameters(mass_grains = 150.0, caliber_in = 0.308, bc = 0.3894, drag_model = :G1,
    muzzle_vel_fps = 2700.0, temp_F = 60.0, pressure_inhg = 30.0, humidity_pct = 67.0,
    twist_in = 10.0, bullet_length_in = 1.13, enable_coriolis = false, enable_spin_drift = false,
    target_range_yd = 2100.0, wind_speed_mph = 1.0, wind_angle_deg = 90.0)
tr1906 = solve_trajectory(m1906)
v0x = tr1906[1].vx
println("   yd    table   retard   rapport   solveur   solveur/retard(t solveur)")
rapports = Float64[]
for x in sort(collect(keys(T1911_VENT)))
    r = T1911_VENT[x] / retard1911(x)
    800 <= x <= 2400 && push!(rapports, r)
    if x <= 2000
        z = a_distance(tr1906, x * YD, :windage_m) / IN
        t = a_distance(tr1906, x * YD, :time)
        lag = MPH / IN * (t - x * YD / v0x)
        @printf("  %4d   %5.1f   %6.2f    %.3f    %6.2f     %.3f\n", x, T1911_VENT[x], retard1911(x), r, z, z / lag)
    else
        @printf("  %4d   %5.1f   %6.2f    %.3f\n", x, T1911_VENT[x], retard1911(x), r)
    end
end
@printf("\n  rapport table / retard de 800 a 2400 yd : %.3f a %.3f (moyenne %.3f)\n",
        minimum(rapports), maximum(rapports), sum(rapports) / length(rapports))
# Garde : une coquille de transcription dans l'une ou l'autre table casserait cette
# constance ; c'est elle qui fonde la lecture ci-dessous.
maximum(rapports) - minimum(rapports) <= 0.010 ||
    error("table de 1911 : le rapport vent / retard n'est plus constant ; relire la transcription")

# ---------------------------------------------------------------------------
# 3. Saut vertical du au vent traversier
# ---------------------------------------------------------------------------
const MOA = 10800 / pi
println()
println("=" ^ 78)
println("3. Saut vertical du au vent traversier : K = k_a^2 C_La / C_Ma")
println("=" ^ 78)
ka2(Ix_gcm2, m_g, d_m) = Ix_gcm2 * 1e-7 / (m_g * 1e-3 * d_m^2)
# BRL-MR-3733 (McCoy, 1988), tables 2 a 4 : moyennes des coups pres de Mach 2,2
# ou C_La est donne (M118 : 3 coups ; 190 : le seul ; 168 : 2 coups, C_Ma sur 4).
const T3733 = [(:m118, "M118 173 gr", 2.60, (2.54 + 2.57 + 2.55) / 3),
               (:sierra190, "Sierra 190 gr", 3.02, (2.82 + 2.83) / 2),
               (:sierra168, "Sierra 168 gr (3733)", 2.69, (2.61 + 2.69 + 2.66 + 2.62) / 4)]
lignesK = Tuple{String,Float64,Float64,Float64,Float64}[]          # nom, k_a2, CLa/CMa, K, l
for (w, nom, cla, cma) in T3733
    q = BRL3733_PHYSICAL[w]
    push!(lignesK, (nom, ka2(q.Ix, q.mass_g, 7.82e-3), cla / cma, 0.0, q.len_cal))
end
# 168 gr de McCoy (ses tables, celles du 6-DOF du depot), a la bouche : Mach 2,33
let M = 2600 / 1116.45, lb_in2 = 0.45359237 * 6.4516e-4
    sp = mccoy_308_168_shot()
    push!(lignesK, ("Sierra 168 gr (McCoy, MEB)", sp.Ix / (sp.mass_grains * 6.479891e-5 * (0.308 * 0.0254)^2),
                    interp_table(MCCOY_308_168_CLA, M) / interp_table(MCCOY_308_168_CMA0, M), 0.0, 1.226 / 0.308))
end
# M855 et SS109 (BRL-MR-3476), a 3000 fps : Mach 2,69 ; C_La = C_Na - C_D
for (w, nom) in ((:m855, "M855"), (:ss109, "SS109"))
    a = brl3476_aero(w); q = BRL3476_PHYSICAL[w]; M = 3000 / 1116.45
    c(x) = x isa Function ? (applicable(x, 1.0, 1.0) ? x(M, 0.0) : x(M)) : x
    push!(lignesK, (nom, ka2(q.Ix, q.mass_g, 5.69e-3), (c(a.CNa) - a.Cd0_func(M)) / c(a.CMa), 0.0, q.len_cal))
end
lignesK = [(n, k, r, k * r, l) for (n, k, r, _, l) in lignesK]
println("  balle                         k_a^2   C_La/C_Ma     K       l     K*l")
for (n, k, r, K, l) in lignesK
    @printf("  %-28s %.4f    %.3f     %.4f   %.2f   %.3f\n", n, k, r, K, l, K * l)
end
kl = [K * l for (_, _, _, K, l) in lignesK]
@printf("  K*l : %.3f a %.3f, moyenne %.3f ; le solveur prend %.2f\n", minimum(kl), maximum(kl), sum(kl) / length(kl), WIND_JUMP_KL)
maximum(abs.(kl ./ WIND_JUMP_KL .- 1)) <= 0.08 ||
    error("saut du au vent : K*l mesure sort de +-8 % de WIND_JUMP_KL")

# Le 6-DOF du depot : vent de 10 mph de chaque cote, angle de depart fige au zero
# sans vent ; la moitie de la difference des hauteurs, en pente sur 50 a 500 m.
function withp(sp::ShotParameters6DOF; kw...)
    nt = NamedTuple{fieldnames(ShotParameters6DOF)}(Tuple(getfield(sp, f) for f in fieldnames(ShotParameters6DOF)))
    return ShotParameters6DOF(; merge(nt, (; kw...))...)
end
function y_a(res, x)
    i = findfirst(s -> s.x >= x, res)
    a, b = res[i-1], res[i]
    return a.y + (x - a.x) / (b.x - a.x) * (b.y - a.y)
end
function saut6dof(sp0)
    base = withp(sp0; initial_pitch_rate = 0.0, initial_yaw_deg = 0.0, wind_speed_mph = 0.0,
                 zero_range_yd = 100.0, target_range_yd = 600.0, record_every = 10)
    r0 = solve_6dof(base)
    th = rad2deg(atan(r0[1].v, r0[1].u))
    fige(w, ang) = solve_6dof(withp(base; launch_angle_deg = th, wind_speed_mph = w, wind_angle_deg = ang))
    rg, rd = fige(10.0, 90.0), fige(10.0, 270.0)
    xs = collect(50.0:10.0:500.0)
    ys = [(y_a(rd, x) - y_a(rg, x)) / 2 for x in xs]               # > 0 : vent de droite fait monter
    xm, ym = sum(xs) / length(xs), sum(ys) / length(ys)
    return sum((xs .- xm) .* (ys .- ym)) / sum((xs .- xm) .^ 2)    # rad
end
J6_168  = saut6dof(mccoy_308_168_shot())
J6_m855 = saut6dof(brl3476_shot(:m855; muzzle_vel_fps = 3000.0, twist_in = 7.0))
K168  = lignesK[4][4]; Km855 = lignesK[5][4]
Jth(K, d, T, V) = K * (2pi / (T / d)) * (10 * 0.44704) / (V * 0.3048)
Jth_168  = Jth(K168, 0.308, 12.0, 2600.0)
Jth_m855 = Jth(Km855, 0.224, 7.0, 3000.0)
Jsol_168  = wind_jump_rad(ShotParameters(mass_grains = 168.0, caliber_in = 0.308, bullet_length_in = 1.226,
                                         muzzle_vel_fps = 2600.0, twist_in = 12.0, wind_speed_mph = 10.0, wind_angle_deg = 270.0))
Jsol_m855 = wind_jump_rad(ShotParameters(mass_grains = 62.0, caliber_in = 0.224, bullet_length_in = 4.05 * 0.224,
                                         muzzle_vel_fps = 3000.0, twist_in = 7.0, wind_speed_mph = 10.0, wind_angle_deg = 270.0))
println()
println("  Saut pour 10 mph de droite (MOA, + vers le haut)   theorie   6-DOF   solveur (K*l = 0,46)")
@printf("  168 gr de McCoy, 2600 fps, 1:12                   %.3f     %.3f    %.3f\n", Jth_168 * MOA, J6_168 * MOA, Jsol_168 * MOA)
@printf("  M855, 3000 fps, 1:7                               %.3f     %.3f    %.3f\n", Jth_m855 * MOA, J6_m855 * MOA, Jsol_m855 * MOA)
println("  Litz (3e ed., p. 89) cite 0,35 MOA de McCoy pour le premier cas.")
for (nom, a, b, tol) in (("6-DOF / theorie, 168", J6_168, Jth_168, 0.02), ("6-DOF / theorie, M855", J6_m855, Jth_m855, 0.02),
                         ("solveur / theorie, 168", Jsol_168, Jth_168, 0.08), ("solveur / theorie, M855", Jsol_m855, Jth_m855, 0.08))
    abs(a / b - 1) <= tol || error("saut du au vent, $nom : $(round(a * MOA, digits = 4)) contre $(round(b * MOA, digits = 4)) MOA")
end

# ---------------------------------------------------------------------------
# 4. Hors du domaine : M80, traçante M62, .50 M33 et M8, .22 LR
# ---------------------------------------------------------------------------
println()
println("=" ^ 78)
println("4. Saut du au vent hors des cinq balles : rapport K mesure / K de la regle")
println("=" ^ 78)
moy(x) = sum(x) / length(x)
ka2mm(Ix_gcm2, m_g, d_mm) = Ix_gcm2 / (m_g * (d_mm / 10)^2)
regleK(l) = min(WIND_JUMP_KL / l, WIND_JUMP_KMAX)
# Piddington, table II : Mach, C_Ma, C_Na, C_D0, incidence (deg)
const P_M80 = [2.769 1.74 2.50 0.278 3.2; 2.744 1.80 2.60 0.280 4.0; 2.516 1.80 2.70 0.293 5.6
               2.464 1.77 2.80 0.281 5.2; 2.448 1.81 2.60 0.289 0.6; 2.445 1.79 2.00 0.293 0.6
               2.410 1.86 3.00 0.298 7.1]
const P_M62 = [2.849 1.54 2.70; 2.823 1.52 2.80; 2.510 1.54 3.10; 2.497 1.52 3.00]
const P_M62_CD0 = 0.349                 # fig. A-2, traceur eteint, Mach 2,5 (validation_brl1833.jl)
M0_762 = 2850 * 0.3048 / 340.3
r80 = [r for r in eachrow(P_M80) if abs(r[1] - M0_762) <= 0.15]
K80 = ka2mm(0.088 * 6.4516, 9.446, 7.823) * moy([r[3] - r[4] for r in r80 if r[5] >= 1.0]) / moy([r[2] for r in r80])
r62 = [r for r in eachrow(P_M62) if abs(r[1] - M0_762) <= 0.15]
K62 = ka2mm(0.0918 * 6.4516, 9.035, 7.823) * (moy([r[3] for r in r62]) - P_M62_CD0) / moy([r[2] for r in r62])
# BRL-MR-3810, tables 2 et 3 : Mach, incidence (deg), C_Ma, C_La
const B_M33 = [2.653 1.63 3.01 2.21; 2.589 2.54 3.01 2.41; 2.570 1.98 3.07 2.20]
const B_M8  = [2.686 1.39 2.88 2.69; 2.669 4.62 2.81 2.48; 2.639 2.54 2.85 2.45; 2.628 12.81 2.65 3.26
               2.605 2.08 2.87 2.38; 2.600 1.75 2.92 2.43; 2.511 12.58 2.76 3.30; 2.508 13.57 2.82 3.40]
M0_50 = 2950 / 1116.45
K50(t, Ix, m) = (r = [x for x in eachrow(t) if abs(x[1] - M0_50) <= 0.15 && x[2] < 5.0];
                 ka2mm(Ix, m, 12.95) * moy([x[4] for x in r]) / moy([x[3] for x in r]))
K33 = K50(B_M33, 7.85, 42.02); K8 = K50(B_M8, 7.84, 41.98)
# BRL-MR-3877 : Eley Tenex, 1090 ft/s, 1:16, 10 mph plein travers, 50 m. Impacts releves
# (mm, + a droite et en haut) : vent de 9 h et de 3 h.
const FIG31 = ((32.2, -8.6), (-32.2, 9.5))          # 6-DOF du BRL
const FIG34 = ((33.6, -9.3), (-32.7, 9.2))          # son eq. (12)
n22 = 16 / (5.69 / 25.4)
m_par_K = (2pi / n22) * (10 * MPH) / (1090 * 0.3048) * 50.0
Kfig(f) = moy([abs(f[1][2]), abs(f[2][2])]) / 1000 / m_par_K
K22_6dof = Kfig(FIG31); K22_eq12 = Kfig(FIG34)
K22_coef = ka2mm(0.0915, 2.59, 5.69) * 2.00 / 1.53
lignes4 = [("M80, 7,62 mm (BRL-MR-1833)", K80, 1.108 / 0.308),
           (".50 M33 (BRL-MR-3810)", K33, 4.46),
           (".50 M8 (BRL-MR-3810)", K8, 4.46),
           (".22 LR Tenex, 6-DOF du BRL", K22_6dof, 2.06),
           (".22 LR Tenex, eq. (12) de McCoy", K22_eq12, 2.06),
           (".22 LR Tenex, coefficients", K22_coef, 2.06),
           ("M62 traçante (BRL-MR-1833)", K62, 1.322 / 0.308)]
println("  balle                              l      K mesure   K*l    / 0,46/l   / regle (plafond $(WIND_JUMP_KMAX))")
for (n, K, l) in lignes4
    @printf("  %-33s %.2f    %.4f    %.3f    %.2f       %.2f\n", n, l, K, K * l, K * l / WIND_JUMP_KL, K / regleK(l))
end
# Le solveur sur la .22 LR : 40 gr, longueur 2,06 cal, 1090 ft/s, 1:16, 10 mph de 9 h, 50 m.
J22 = wind_jump_rad(ShotParameters(mass_grains = 40.0, caliber_in = 0.224, bullet_length_in = 2.06 * 0.224,
                                   muzzle_vel_fps = 1090.0, twist_in = 16.0, wind_speed_mph = 10.0,
                                   wind_angle_deg = 90.0))
D22 = moy([abs(FIG31[1][2]), abs(FIG31[2][2])])
println()
@printf("  .22 LR a 50 m, 10 mph de 9 h : solveur %.1f mm (sans plafond %.1f), 6-DOF du BRL -%.1f mm\n",
        J22 * 50e3, -(WIND_JUMP_KL / 2.06) * (2pi / n22) * (10 * MPH) / (1090 * 0.3048) * 50e3, D22)
@printf("  rapport vertical / horizontal au 6-DOF : %.2f (McCoy : \"approximately 1:4\")\n",
        D22 / moy([abs(FIG31[1][1]), abs(FIG31[2][1])]))
for (n, K, l) in lignes4[1:end-1]
    abs(K / regleK(l) - 1) <= WIND_JUMP_UNCERTAINTY ||
        error("saut du au vent, $n : K mesure $(round(K, digits = 4)) hors de +-$(WIND_JUMP_UNCERTAINTY) de la regle")
end
abs(-J22 * 50e3 / D22 - 1) <= 0.05 || error("saut du au vent, .22 LR : le solveur s'ecarte de plus de 5 % du 6-DOF du BRL")
K62 / regleK(1.322 / 0.308) > 1.5 ||
    error("saut du au vent : la traçante M62 rentre dans la regle ; revoir la lecture du banc")

println("""

  LECTURE

  1. LE VENT PAR ZONES EST JUSTE.  Integre zone par zone, il redonne la somme
     de McCoy (eq. 21) sur notre propre trajectoire a 0,01 % pres, et ses deux
     exemples a 0,8 % pres, avec une trainee G7 calee sur son seul temps de vol
     a 1000 m (ses vitesses intermediaires a 0,7 % pres). Les deux vents de
     McCoy ont la meme moyenne que le vent constant de 5 m/s, et donnent 4,0 et
     5,7 m au lieu de 4,8 : c'est le vent pres du tireur qui compte, la moitie
     du parcours la plus proche portant 61 % de la deviation.

  2. LA COLONNE DE VENT DE 1911 EST CALCULEE.  Elle vaut 0,87 fois la regle du
     retard sur les temps de vol de la meme table, entre 0,865 et 0,873 de
     800 a 2400 yd (plus court, l'arrondi au dixieme de pouce brouille le
     rapport) : une serie de tirs ne donne pas une telle regularite. Les tirs
     dont parle le manuel ont fixe un coefficient (la table de vent a 10 mph,
     p. 65, le dit d'ailleurs "[Computed.]"). Elle ne controle donc pas la
     forme du modele de vent ; elle dit seulement que les tirs de l'epoque
     trouvaient 13 % de deviation de moins par mph annonce que la theorie.

  3. CE COEFFICIENT N'EST PAS EXPLIQUE.  McCoy montre que la regle du retard
     est exacte pour un point materiel (p. 12, table 2), et notre solveur la
     suit exactement sur son propre temps de vol (rapport 1,000). Piste
     partielle : l'anemometre a quatre coupelles du Weather Bureau
     surestimait le vent, de 0 % a 10 mph a 10 % a 20 mph
     (WBAN, Manual of Surface Observations, table 8-6, reproduite dans
     l'historique du Weather Bureau de 1963, annexe V, p. 51) ; rien ne dit que
     les tirs de 1911 l'aient employe. La regle de l'Army citee par Whelen
     (Small Arms Design and Ballistics, vol. 2, p. 132 : distance en
     centaines de yards x vent en mph / 10, en minutes) est plus basse encore,
     10,5 po par mph a 1000 yd ; son tir "grossier" a 500 yd (25 po pour
     10 mph, p. 132) est a 0,93 du retard. Le solveur garde la regle exacte.

  4. LE SAUT DU AU VENT EST CELUI DE LA THEORIE LINEAIRE, A K PRES.  Le 6-DOF
     du depot, sur les coefficients mesures, la retrouve a 1 % pres sur le
     168 gr et la M855 : ce n'est pas une validation experimentale, les deux
     reposent sur la meme physique, et aucun tir publie n'isole l'effet. Ce
     que le solveur ajoute, c'est K sans coefficients : K*l varie de 0,43 a
     0,49 sur les cinq balles mesurees, d'ou +-7 % sur elles, et +-20 % comme
     marge annoncee (WIND_JUMP_UNCERTAINTY) au-dela. Pas a droite : un vent de
     gauche fait tirer bas, un vent de droite haut ; 0,43 MOA pour 10 mph sur
     une .308 175 gr a 2600 fps au pas de 1:10, soit 12 cm a 1000 m.

  5. LA REGLE TIENT DE LA .224 A LA .50, PAS POUR LA .22 LR NI LES TRAÇANTES.
     Sur la M80 (3,6 calibres) et les .50 M33 et M8 (4,46), le K mesure vaut
     0,81 a 1,08 fois 0,46/l : dans la marge. La .22 LR de match en sort :
     2,06 calibres, lancee a Mach 0,98 ou C_Ma passe par son maximum, son K
     vaut 0,68 fois 0,46/l au 6-DOF de McCoy, et le solveur lui donnait 13 mm
     de saut a 50 m pour 10 mph au lieu de 9 (le 10 de la cible mesure
     10,4 mm). D'ou le plafond K <= 0,15, tire de ce seul 6-DOF ; il ne
     touche que les balles de moins de 3,07 calibres, et rien n'est mesure
     entre 2,1 et 3,6. McCoy en tire une regle de tireur : un clic de hausse
     pour quatre de derive par vent traversier (BRL-MR-3877, p. 9). La
     traçante M62 depasse la regle de 76 % : son centre de gravite recule
     et son C_Ma baisse, la cause meme de sa derive gyroscopique trop forte
     (validation_brl1833.jl) ; les traçantes restent hors regle.
""")
