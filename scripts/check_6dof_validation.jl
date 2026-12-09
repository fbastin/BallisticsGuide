# Cas publiés du 6-DOF, recalculés et confrontés à des tolérances écrites.
#
#   julia scripts/check_6dof_validation.jl             # sort en 1 si un écart dépasse sa tolérance
#   julia scripts/check_6dof_validation.jl --verbose   # affiche chaque contrôle
#   julia scripts/check_6dof_validation.jl --selftest  # C_D0 du 105 mm majoré de 5 % : le contrôle doit mordre
#
# POURQUOI. Les dix scripts validation_*.jl de la racine IMPRIMENT des comparaisons ; aucun ne
# s'arrête sur un écart, et aucun ne tourne en CI. La portance du 6-DOF a compté deux fois la
# traînée pendant des mois sans que rien ne bouge : l'exposant de croissance du bras lent était
# à 1,052 pour 1,283 en théorie linéaire, les deux portées à 70° du 105 mm à −2,0 et −2,5 %, et
# un commentaire expliquait l'écart. Ce contrôle fige les grandeurs qui l'auraient vu.
#
# CE QUI EST TENU (McCoy, Modern Exterior Ballistics, 2e éd.) :
#   - la théorie linéaire du §10.11 : exposant de croissance du bras lent entre 100 et 300 m,
#     mesuré sur le 6-DOF contre celui que donne λ_S le long du même parcours ;
#   - le cas 9.1 (.308, 168 gr) : S_g à la bouche et à 1 000 yd, quatre amplitudes de lacet
#     (figures 9.2 à 9.5), le bras lent « stabilisé à environ 5° » de 900 à 1 000 yd, la
#     distance par tour du cône lent à 200, 600 et 900 yd, dérive à 1 000 yd sans
#     perturbation, élévation du zéro à 1 000 yd ;
#   - le cas 9.2 (105 mm HE M1, pas 1/18) : portée, durée de vol et sommet des quatre
#     trajectoires de la p. 201, S_g des deux pas, oscillation à l'apogée (figure 9.11).
#
# LES TOLÉRANCES sont celles de la lecture des sources, pas celles de nos résultats : les
# chiffres du livre sont arrondis (S_g 1,70 ; portées à 10 m ou 100 m), et les amplitudes de
# lacet se lisent sur des figures.
#
# LE LACET MAXIMAL SUR 1 000 YD N'EST PLUS TENU. Le livre dit qu'il ne dépasse « jamais » 5° ;
# le solveur atteint 5,47°, et une borne à 5,5° le tenait jusqu'au 2026-12-09, faute
# d'explication. L'explication : le bras LENT plafonne bien vers 5,1-5,2°, où la théorie
# quasi linéaire place son équilibre (λ_S = 0) ; c'est le bras RAPIDE qui s'éveille après
# 950 yd. Sur un cône de 5,2°, il voit la pente en α² du moment de Magnus (C_Mpα effectif
# voisin de +2,3 au lieu des +0,06 tabulés), et l'amortissement subsonique, C_Mq + C_Mα̇ =
# +1,2, ne le retient plus : 0,03° à 955 yd, 0,29° à 1 000, 3,7° à 1 100. Le « jamais » de
# McCoy résume ses figures 9.2 à 9.5, qui s'arrêtent à 900 yd. On tient donc ce qu'il écrit :
# 5,0° sur 870-900 yd, et le bras lent, moyenne des extrêmes, « about 5 » jusqu'à 1 000.
#
# Julia seul, bibliothèque standard : une dizaine de secondes, le double pour l'autotest.

include(joinpath(@__DIR__, "..", "src", "CompetitionBallistics.jl"))
using Printf
import .CompetitionBallistics.SixDOF: AeroCoefficients6DOF, mccoy_308_168_shot, mccoy_308_168_aero,
       mccoy_105mm_m1_shot, mccoy_105mm_m1_aero, solve_6dof, initial_spin_rate,
       gyroscopic_stability_6dof, MCCOY_308_168_CMA0, MCCOY_105_CMA0, _body_axes
import .CompetitionBallistics.DragModels: interp_table

const VERBOSE = "--verbose" in ARGS
const SELFTEST = "--selftest" in ARGS
const ECHECS = String[]
const N = Ref(0)

function tenir(nom, valeur, publie, tol; unite = "")
    N[] += 1
    ok = abs(valeur - publie) <= tol
    ok || push!(ECHECS, @sprintf("%s : %.4g%s pour %.4g%s attendu (tolérance ±%.3g)", nom, valeur, unite, publie, unite, tol))
    VERBOSE && @printf("  %-4s %-52s %10.4f   réf. %9.4f ± %.3g\n", ok ? "ok" : "ÉCART", nom, valeur, publie, tol)
end
ecart_pct(x, ref) = 100 * (x / ref - 1)

# ── Théorie linéaire, constantes du §10.11 ─────────────────────────────────────────────────
# Coefficients constants, sans traînée de lacet ni Magnus de force, C_lp choisi pour garder
# pd/V constant : le bras lent croît alors comme exp(∫λ_S ds), à comparer au 6-DOF.
function lineaire()
    CD0, CLA, CMA, CMQ, CMPA = 0.331, 2.75, 2.63, -8.2, -0.22
    base = mccoy_308_168_shot()
    m = base.mass_grains * 0.06479891e-3; d = base.caliber_in * 0.0254; S = π * d^2 / 4
    Ix, Iy = base.Ix, base.Iy
    aero = AeroCoefficients6DOF(Cd0_func = Ma -> CD0, Cda2 = 0.0, CNa = CLA + CD0, CMa = CMA,
                                Clp = -CD0 * Ix / (m * d^2), CMq_CMad = CMQ, CNpa = 0.0, CMpa = CMPA,
                                provenance = :measured)
    tr = solve_6dof(mccoy_308_168_shot(aero = aero, initial_pitch_rate = 2.5, target_range_yd = 330.0,
                                       record_every = 4, launch_angle_deg = 0.0))
    pref = 1.2250 * S * d / (2m); kx2 = m * d^2 / Ix; ky2 = m * d^2 / Iy; M = pref * ky2 * CMA
    function lamS(P)
        H = pref * (CLA - CD0 - ky2 * CMQ); T = pref * (CLA + kx2 * CMPA)
        return -0.5 * (H + P * (2T - H) / sqrt(P^2 - 4M))
    end
    fen(x0) = (idx = findall(p -> abs(p.x - x0) <= 3.5, tr); sum(tr[i].alpha_t for i in idx) / length(idx))
    i1 = findfirst(p -> p.x >= 100.0, tr); i2 = findfirst(p -> p.x >= 300.0, tr)
    G = 0.0
    for i in i1:i2-1
        P = (Ix / Iy) * tr[i].p_spin * d / tr[i].v_total
        G += lamS(P) * 0.5 * (tr[i+1].v_total + tr[i].v_total) * (tr[i+1].t - tr[i].t) / d
    end
    tenir("§10.11 croissance du bras lent, ln α(300 m)/α(100 m)", log(fen(300.0) / fen(100.0)), G, 0.01 * G)
end

# ── Cas 9.1 : .308, 168 gr Sierra International, 2 600 fps, 1:12, zéro à 1 000 yd ─────────
function cas91()
    sp = mccoy_308_168_shot()
    d = sp.caliber_in * 0.0254; v0 = sp.muzzle_vel_fps * 0.3048
    Sg = gyroscopic_stability_6dof(sp.Ix, initial_spin_rate(v0, sp.twist_in * 0.0254), 1.225,
                                   π * d^2 / 4, d, sp.Iy, v0, interp_table(MCCOY_308_168_CMA0, v0 / 340.3))
    tenir("9.1 S_g à la bouche", Sg, 1.70, 0.005)
    tr = solve_6dof(mccoy_308_168_shot(record_every = 5))
    fin = tr[end]
    tenir("9.1 S_g à 1 000 yd, figure 9.6", gyroscopic_stability_6dof(sp.Ix, fin.p_spin, 1.225, π * d^2 / 4, d,
          sp.Iy, fin.v_total, interp_table(MCCOY_308_168_CMA0, fin.mach)), 5.8, 0.1)
    yd(p) = p.x / 0.9144
    env(a, b) = rad2deg(maximum(p.alpha_t for p in tr if a <= yd(p) <= b))
    tenir("9.1 premier maximum de lacet, 0-30 yd (°)", env(0, 30), 2.0, 0.1)
    tenir("9.1 lacet 180-200 yd, figure 9.3 (°)", env(180, 200), 1.75, 0.15)
    tenir("9.1 lacet 580-600 yd, figure 9.4 (°)", env(580, 600), 2.2, 0.2)
    tenir("9.1 lacet 870-900 yd, figure 9.5 (°)", env(870, 900), 5.0, 0.15)
    # Bras lent : milieu des extrêmes par fenêtre de 25 yd, le bras rapide s'y annulant.
    lent = [(env(a, a + 25) + rad2deg(minimum(p.alpha_t for p in tr if a <= yd(p) <= a + 25))) / 2
            for a in 900:25:975]
    tenir("9.1 bras lent 900-1000 yd, « about 5 degrees » (°)", sum(lent) / length(lent), 5.0, 0.25)
    # Distance par tour du cône lent : pente de la phase de l'axe autour de sa position moyenne,
    # repérée dans le plan normal à la vitesse (β à droite, α en haut).
    function tour_ft(y0)
        pts = [p for p in tr if abs(yd(p) - y0) <= 40]
        ab = map(pts) do p
            b1 = _body_axes(p.q0, p.q1, p.q2, p.q3)[1]
            vh = (p.u, p.v, p.w) ./ p.v_total
            ez = (-vh[3], 0.0, vh[1]) ./ hypot(vh[1], vh[3])
            eu = (ez[2]*vh[3] - ez[3]*vh[2], ez[3]*vh[1] - ez[1]*vh[3], ez[1]*vh[2] - ez[2]*vh[1])
            (sum(b1 .* eu), sum(b1 .* ez))
        end
        ma = sum(first, ab) / length(ab); mb = sum(last, ab) / length(ab)
        ph = [atan(a - ma, b - mb) for (a, b) in ab]
        for k in 2:length(ph)
            ph[k] = ph[k-1] + rem2pi(ph[k] - ph[k-1], RoundNearest)
        end
        X = [p.x for p in pts]; xm = sum(X) / length(X); fm = sum(ph) / length(ph)
        pente = sum((X .- xm) .* (ph .- fm)) / sum((X .- xm) .^ 2)
        return 2π / abs(pente) / 0.3048
    end
    for (y0, pub) in ((200, 47.0), (600, 62.0), (900, 77.0))
        tenir("9.1 cône lent à $y0 yd, distance par tour (ft)", tour_ft(y0), pub, 2.0)
    end
    tenir("9.1 élévation du zéro à 1 000 yd (mrad)", 1000 * atan(tr[1].v, tr[1].u), 14.68, 0.02)
    tenir("9.1 hauteur au zéro, 1 000 yd (m)", tr[end].y, 0.0, 0.001)
    sans = solve_6dof(mccoy_308_168_shot(initial_pitch_rate = 0.0, record_every = 50))
    tenir("9.1 dérive à 1 000 yd sans perturbation (po)", sans[end].z / 0.0254, 9.3, 0.15)
end

# ── Cas 9.2 : obus de 105 mm HE M1, pas 1/18, p. 201 ──────────────────────────────────────
function cas92()
    D = 0.1048; S = π * D^2 / 4
    for (ch, v) in ((1, 205.0), (7, 493.0)), (tw, pub) in ((18.0, 3.1), (25.0, 1.6))
        s = gyroscopic_stability_6dof(0.02326, initial_spin_rate(v, tw * D), 1.225, S, D, 0.23118, v,
                                      interp_table(MCCOY_105_CMA0, v / 340.3))
        tenir("9.2 S_g charge $ch, 1/$(round(Int, tw))", s, pub, 0.06)
    end
    aero = mccoy_105mm_m1_aero()
    if SELFTEST
        a = aero
        aero = AeroCoefficients6DOF(; (f => getfield(a, f) for f in fieldnames(AeroCoefficients6DOF)
                                       if f !== :Cd0_func)..., Cd0_func = Ma -> 1.05 * a.Cd0_func(Ma))
    end
    for (ch, qe, xr, tr_, hr) in ((1, 45, 3760.0, 28.5, 1000.0), (1, 70, 2320.0, 38.5, 1750.0),
                                  (7, 45, 11500.0, 52.5, 3460.0), (7, 70, 7300.0, 70.5, 6000.0))
        tj = solve_6dof(mccoy_105mm_m1_shot(twist_cal = 18, charge = ch, qe_deg = qe, aero = aero))
        tenir("9.2 Ch$ch/$(qe)° portée (écart %)", ecart_pct(tj[end].x, xr), 0.0, 0.5)
        tenir("9.2 Ch$ch/$(qe)° durée de vol (écart %)", ecart_pct(tj[end].t, tr_), 0.0, 0.5)
        tenir("9.2 Ch$ch/$(qe)° sommet (écart %)", ecart_pct(maximum(p.y for p in tj), hr), 0.0, 0.5)
        if (ch, qe) == (1, 45)      # figure 9.11 : cône de K_S = 1,9° autour de β_R = 2,1°
            n = length(tj); k = argmax([p.y for p in tj])
            v = [rad2deg(p.alpha_t) for p in tj[max(1, k - n ÷ 20):min(n, k + n ÷ 20)]]
            tenir("9.2 Ch1/45° lacet minimal à l'apogée (°)", minimum(v), 0.2, 0.15)
            tenir("9.2 Ch1/45° lacet maximal à l'apogée (°)", maximum(v), 4.0, 0.15)
        end
    end
end

if SELFTEST
    # Les portées de la charge 7 (supersonique, 11 et 7 km) réagissent à 2 % ; celles de la
    # charge 1 (subsonique, 205 m/s) à 0,4-0,6 %, sous la tolérance pour l'une : l'autotest
    # exige les deux premières, pas les quatre.
    cas92()
    if any(e -> startswith(e, "9.2 Ch7/45° portée"), ECHECS) && any(e -> startswith(e, "9.2 Ch7/70° portée"), ECHECS)
        println("Autotest : C_D0 du 105 mm majoré de 5 %, $(length(ECHECS)) écarts signalés dont les deux portées",
                " de la charge 7 — le contrôle mord.")
    else
        println("Autotest ÉCHOUÉ : C_D0 majoré de 5 % sans que les portées de la charge 7 soient signalées.")
        foreach(e -> println("  ", e), ECHECS)
        exit(1)
    end
else
    lineaire(); cas91(); cas92()
    if isempty(ECHECS)
        println("Cas publiés du 6-DOF : $(N[]) contrôles conformes.")
    else
        println("Cas publiés du 6-DOF : $(length(ECHECS)) écart(s) sur $(N[]) contrôles.")
        foreach(e -> println("  ÉCART  ", e), ECHECS)
        exit(1)
    end
end
