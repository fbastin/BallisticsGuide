#!/usr/bin/env python3
"""Contrôle : les démonstrations publiées tiennent-elles encore ?

    python3 scripts/check_derivations.py             # sort en 1 si une démonstration ne tient plus
    python3 scripts/check_derivations.py --verbose   # chaque étape, démontrée ou non
    python3 scripts/check_derivations.py --selftest  # chaque démonstration faussée doit échouer

POURQUOI. Les autres contrôles comparent des NOMBRES : deux portages entre eux, le solveur
à une référence tierce, aux tables des fabricants, aux cas de McCoy ; les tests des leçons
recalculent chaque nombre cité. Aucun ne relit une DÉMONSTRATION. Le manuel et les leçons
écrivent pourtant des chaînes de calcul que le lecteur est invité à suivre : de l'équation
du lacet à la formule de Miller, de la dérive à sqrt(S_g), du bilan d'erreurs à sa somme
quadratique. Une erreur d'algèbre (un facteur 2, un signe, un exposant) n'y déplace aucun
nombre calculé par le solveur et passe donc tous les contrôles. Les vérifications faites à
la main ne sont pas rejouées : celles de la fiche Le Duc (octobre 2026, « recalculé avec
sympy 1.12 ») ne revivent pas si la page change.

COMMENT. Chaque démonstration est réécrite en SymPy, en calcul exact, et ANCRÉE sur le texte
publié : ses formules et ses arrondis doivent figurer mot pour mot dans le fichier (pour les
pages HTML, après décodage des entités et des espaces insécables). Une ancre absente fait
échouer le contrôle : le passage a été réécrit, la démonstration doit être relue et l'ancre
mise à jour avec elle. Les arrondis imprimés (« 13 % ») sont comparés à la valeur exacte,
arrondie comme le texte l'imprime.

AUTOTEST. Chaque démonstration porte au moins une faute qu'on peut lui injecter (un facteur
oublié, un signe, un exposant) ; l'autotest exige que chacune échoue sous chacune de ses
fautes, et qu'une ancre altérée soit vue. Un contrôle qui ne sait pas échouer rassure à tort.

Dépendance : SymPy (1.12 ; « pip install sympy==1.12 »). Rien d'autre que la bibliothèque
standard sinon.
"""

import argparse
import html
import os
import sys

import sympy as sp

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANUEL = 'doc/ballistics_manual.tex'
LECON1 = 'lessons/01-bilan-erreurs/index.html'
LECON2 = 'lessons/02-stabilite/index.html'

_textes = {}


def texte(chemin):
    """Le fichier tel que le lit un humain : entités HTML décodées, espaces insécables
    ramenées à des espaces (le .tex est lu tel quel)."""
    if chemin not in _textes:
        with open(os.path.join(RACINE, chemin), encoding='utf-8') as f:
            s = f.read()
        if chemin.endswith('.html'):
            s = html.unescape(s)
        _textes[chemin] = s.replace('\u00a0', ' ').replace('\u202f', ' ')
    return _textes[chemin]


def nul(expr):
    """Vrai si l'expression est identiquement nulle."""
    return sp.simplify(sp.expand(expr)) == 0


def pourcent(x):
    """Pourcentage entier, arrondi comme l'imprime le texte."""
    return int(round(float(x) * 100))


P = dict(positive=True)


# --- 1. Du lacet à S_g ----------------------------------------------------------------------

def lacet(faute=None):
    Iy, Ix, p, Ma, t = sp.symbols('I_y I_x p M_alpha t', **P)
    rho, v, A, d, CMa = sp.symbols('rho v A d C_Malpha', **P)
    w = sp.Symbol('omega')
    xi = sp.exp(sp.I * w * t)
    signe = 1 if faute == 'signe' else -1
    equation = Iy * sp.diff(xi, t, 2) + signe * sp.I * Ix * p * sp.diff(xi, t) - Ma * xi
    carac = Iy * w**2 - Ix * p * w + Ma
    yield ("ξ = e^{iωt} dans I_y ξ'' − i I_x p ξ' − M_α ξ = 0 donne I_y ω² − I_x p ω + M_α = 0",
           nul(sp.simplify(equation / xi) + carac))
    delta = Ix**2 * p**2 - 4 * Iy * Ma
    racines = [(Ix * p + s * sp.sqrt(delta)) / (2 * Iy) for s in (1, -1)]
    yield ("ω = (I_x p ± √(I_x² p² − 4 I_y M_α)) / (2 I_y) annule l'équation caractéristique",
           all(nul(carac.subs(w, r)) for r in racines))
    Sg = Ix**2 * p**2 / (4 * Iy * Ma)
    yield ("discriminant = 4 I_y M_α (S_g − 1) : réel ⇔ S_g > 1, avec S_g = I_x² p² / (4 I_y M_α)",
           nul(delta - 4 * Iy * Ma * (Sg - 1)))
    D = sp.Symbol('D', **P)
    lente = (Ix * p - sp.I * sp.sqrt(D)) / (2 * Iy)          # discriminant = −D < 0
    croissance = sp.simplify(sp.Abs(sp.exp(sp.I * lente * t)))
    yield ("discriminant négatif : une racine a une partie imaginaire négative et |e^{iωt}| croît",
           sp.im(lente).is_negative and sp.diff(croissance, t).is_positive)
    demi = 1 if faute == 'demi' else sp.Rational(1, 2)
    Ma_ = demi * rho * v**2 * A * d * CMa
    yield ("avec M_α = ½ ρ v² A d C_Mα : S_g = I_x² p² / (2 ρ A d I_y v² C_Mα)",
           nul(Sg.subs(Ma, Ma_) - Ix**2 * p**2 / (2 * rho * A * d * Iy * v**2 * CMa)))


lacet.fautes = {'signe': "+ i I_x p ξ' au lieu de − i I_x p ξ'",
                'demi': "M_α sans le facteur ½"}
lacet.titre = "Du lacet à S_g (leçon 2, section 8 ; manuel, éq. sg_6dof)"
lacet.ancres = [
    (LECON2, r"I_y\,\ddot\xi - i\,I_x\,p\,\dot\xi - M_\alpha\,\xi = 0"),
    (LECON2, r"M_\alpha = \tfrac12\,\rho\,v^2 A\,d\,C_{M_\alpha}"),
    (LECON2, r"I_y\,\omega^2 - I_x\,p\,\omega + M_\alpha = 0"),
    (LECON2, r"\omega = \frac{I_x\,p \pm \sqrt{I_x^2 p^2 - 4\,I_y M_\alpha}}{2\,I_y}"),
    (LECON2, r"S_g &= \frac{I_x^2\,p^2}{4\,I_y\,M_\alpha}"),
    (LECON2, r"&= \frac{I_x^2\,p^2}{2\,\rho\,A\,d\,I_y\,v^2\,C_{M_\alpha}} > 1"),
    (MANUEL, r"S_g = \frac{I_x^2\,p^2}{2\,\rho\,A\,d\,I_y\,v^2\,C_{M_\alpha}}"),
]


# --- 2. La formule de Miller découle de la forme exacte -------------------------------------

def _sg_miller(faute=None):
    m, d, l, tw, v, rho, kx, ky, c = sp.symbols('m d l t v rho k_x k_y c', **P)
    Ix = kx * m * d**2
    Iy = ky * m * d**2 * (l**2 if faute == 'inertie' else 1 + l**2)
    CMa = c * l
    p = (sp.pi if faute == 'rotation' else 2 * sp.pi) * v / (tw * d)
    A = sp.pi * d**2 / 4
    Sg = Ix**2 * p**2 / (2 * rho * A * d * Iy * v**2 * CMa)
    return Sg, (m, d, l, tw, v, rho, kx, ky, c)


def miller(faute=None):
    Sg, (m, d, l, tw, v, rho, kx, ky, c) = _sg_miller(faute)
    lecon = 8 * sp.pi * kx**2 / (ky * c) * m / (rho * tw**2 * d**3 * l * (1 + l**2))
    yield ("I_x = k_x m d², I_y = k_y m d² (1 + l²), C_Mα = c l, p = 2π v/(t d) donnent "
           "S_g = 8π k_x²/(k_y c) · m / (ρ t² d³ l (1 + l²))", nul(Sg - lecon))
    yield ("la vitesse s'élimine", v not in sp.simplify(Sg).free_symbols)
    yield ("ρ au dénominateur : S_g ∝ 1/ρ", nul(sp.diff(sp.log(Sg), rho) * rho + 1))


miller.fautes = {'rotation': "p = π v/(t d) au lieu de 2π v/(t d)",
                 'inertie': "I_y = k_y m d² l², sans le 1"}
miller.titre = "La formule de Miller découle de la forme exacte (leçon 2, section 8)"
miller.ancres = [
    (LECON2, r"I_x = k_x m d^2"),
    (LECON2, r"I_y = k_y m d^2 (1 + l^2)"),
    (LECON2, r"C_{M_\alpha} = c\,l"),
    (LECON2, r"p = 2\pi v/(t\,d)"),
    (LECON2, r"S_g = \frac{8\pi k_x^2}{k_y\,c} \cdot \frac{m}{\rho\,t^2\,d^3\,l\,(1 + l^2)}"),
    (MANUEL, r"This is the exact form from which the Miller approximation \eqref{eq:miller_sg} is derived."),
]


# --- 3. Les corrections de Miller et ce que les leçons en tirent -----------------------------

def corrections(faute=None):
    v = sp.Symbol('v', **P)
    expo = sp.Rational(1, 2) if faute == 'racine' else sp.Rational(1, 3)
    ecart = (v / 2800) / (v / 2800)**expo - 1      # rapport direct contre racine cubique
    bornes = [abs(ecart.subs(v, x)) for x in (2700, 2900)]
    monotone = sp.diff(ecart, v).subs(v, 2800).is_positive
    yield ("rapport direct contre racine cubique : moins de 2,5 % de 2700 à 2900 fps",
           monotone and max(float(b) for b in bornes) < 0.025)
    yield ("et 27 % à 4000 fps", pourcent(ecart.subs(v, 4000)) == 27)
    Pa, T, Rs = sp.symbols('P T R_s', **P)
    Sg, (m, d, l, tw, *_reste) = _sg_miller()
    rho = sp.Symbol('rho', **P)
    air = Pa * T / Rs if faute == 'gaz' else Pa / (Rs * T)
    rapport = sp.simplify(Sg.subs(rho, air) / (T / Pa))
    yield ("ρ = P/(R T) : S_g ∝ T/P", Pa not in rapport.free_symbols and T not in rapport.free_symbols)
    puissance = 1 if faute == 'pas' else 2
    sg_pas = 1 / tw**puissance
    yield ("S_g ∝ 1/t² : du 1:7,5 au 1:8, 12 % de moins",
           nul(sp.diff(sp.log(Sg), tw) * tw + 2) and pourcent(1 - sg_pas.subs(tw, 8) / sg_pas.subs(tw, 7.5)) == 12)
    forme = 1 / (l * (1 + l**2))
    l0 = sp.Rational(5169, 1000)                    # 1,256 / 0,243, l'exemple de la leçon
    exposant = sp.simplify(sp.diff(sp.log(forme), l) * l)
    yield ("S_g varie à peu près comme l⁻³ : exposant local −2,93 à l = 5,169, −3 à l'infini",
           abs(float(exposant.subs(l, l0)) + 3) < 0.1 and sp.limit(exposant, l, sp.oo) == -3)
    long_ = forme.subs(l, l0 * sp.Rational(106, 100)) / forme.subs(l, l0) - 1
    court = forme.subs(l, l0 * sp.Rational(94, 100)) / forme.subs(l, l0) - 1
    yield ("6 % d'erreur sur la longueur : de −16 à +20 % sur S_g",
           (pourcent(long_), pourcent(court)) == (-16, 20))


corrections.fautes = {'racine': "correction de vitesse en racine carrée",
                      'gaz': "ρ = P T / R",
                      'pas': "S_g ∝ 1/t au lieu de 1/t²"}
corrections.titre = "Corrections de Miller (manuel, Gyroscopic Stability Factor ; leçon 2)"
corrections.ancres = [
    (MANUEL, r"\left(\frac{v_0}{2800}\right)^{1/3}"),
    (MANUEL, r"the discrepancy stays under 2.5\% between 2700 and 2900 fps but reaches 27\% at 4000 fps"),
    (MANUEL, r"so $S_g \propto 1/\rho$"),
    (LECON2, r"\(S_g \propto T/P\)"),
    (LECON2, "Passer du 1:7,5″ au 1:8″ retire 12 % de \\(S_g\\)"),
    (LECON2, "\\(S_g\\) varie à peu près comme \\(l^{-3}\\), si bien que 6 % d’erreur sur la longueur "
             "font de −16 à +20 % sur \\(S_g\\)"),
    (LECON2, r"\times \frac{1}{5{,}169 \times (1 + 5{,}169^2)}"),
]


# --- 4. Stabilité dynamique ----------------------------------------------------------------

def dynamique(faute=None):
    Sd, x = sp.symbols('S_d x', real=True)
    g = Sd * (1 - Sd) if faute == 'critere' else Sd * (2 - Sd)
    yield ("S_d (2 − S_d) est symétrique autour de S_d = 1", nul(g.subs(Sd, 1 + x) - g.subs(Sd, 1 - x)))
    crit = sp.solve(sp.diff(g, Sd), Sd)
    yield ("et y atteint son maximum, 1", crit == [1] and g.subs(Sd, 1) == 1 and sp.diff(g, Sd, 2) < 0)
    positif = sp.solve_univariate_inequality(g > 0, Sd, relational=False)
    yield ("1/S_g > 0 exige S_d (2 − S_d) > 0, soit 0 < S_d < 2 ; et 1/S_g < 1, soit S_g > 1",
           positif == sp.Interval.open(0, 2))
    xp = sp.Symbol('x', positive=True)
    sg_min = 1 / g.subs(Sd, 1 + xp)
    yield ("plus S_d s'écarte de 1, plus S_g doit être grand",
           sp.simplify(sp.diff(sg_min, xp) - 2 * xp / (1 - xp**2)**2) == 0)


dynamique.fautes = {'critere': "1/S_g < S_d (1 − S_d)"}
dynamique.titre = "Stabilité dynamique (manuel, éq. dynamic_stability_criterion ; leçon 2)"
dynamique.ancres = [
    (MANUEL, r"\frac{1}{S_g} < S_d\,(2 - S_d),"),
    (MANUEL, r"a condition symmetric about $S_d = 1$, where the right-hand side reaches its maximum, 1. "
             r"It therefore requires $S_g > 1$ and $0 < S_d < 2$"),
    (MANUEL, r"the further $S_d$ lies from 1, the larger $S_g$ must be"),
    (LECON2, r"\(1/S_g < S_d\,(2 - S_d)\) : elle exige \(S_g > 1\) et \(0 < S_d < 2\)"),
]


# --- 5. Dérive gyroscopique : sqrt(S_g) -----------------------------------------------------

def derive(faute=None):
    p, kappa = sp.symbols('p kappa', **P)
    Sg, _ = _sg_miller()
    Ix, Iy, rho, A, d, v, CMa = sp.symbols('I_x I_y rho A d v C_Malpha', **P)
    exacte = Ix**2 * p**2 / (2 * rho * A * d * Iy * v**2 * CMa)
    yield ("S_g ∝ p² (forme exacte, balle et vitesse fixées)", nul(sp.diff(sp.log(exacte), p) * p - 2))
    accel = kappa * (p**2 if faute == 'accel' else p)     # accélération latérale ∝ p
    S = sp.Symbol('S_g', **P)
    derive_S = accel.subs(p, sp.solve(sp.Eq(exacte, S), p)[0])
    yield ("accélération latérale ∝ p et S_g ∝ p² : dérive ∝ √S_g",
           nul(sp.diff(sp.log(derive_S), S) * S - sp.Rational(1, 2)))
    expo = sp.Rational(1, 3) if faute == 'exposant' else sp.Rational(1, 2)
    corrigee = sp.Rational(295, 100) * (S / sp.Rational(175, 100))**expo
    litz = S + sp.Rational(12, 10)
    yield ("2,95 √(S_g/1,75) égale S_g + 1,2 à S_g = 1,75", nul((corrigee - litz).subs(S, sp.Rational(175, 100))))
    h = corrigee / litz
    extremum = sp.solve(sp.diff(h, S), S)
    bout = [abs(float(h.subs(S, x) - 1)) for x in (sp.Rational(15, 10), sp.Rational(22, 10))]
    yield ("entre S_g = 1,5 et 2,2, moins de 3 % d'écart (extrémum en dehors, à S_g = 1,2)",
           all(not (1.5 < float(e) < 2.2) for e in extremum) and max(bout) < 0.03)
    yield ("55 gr au pas de 1:7, S_g ≈ 3,8 : 13 % de dérive en moins que la forme de Litz",
           pourcent(1 - h.subs(S, sp.Rational(38, 10))) == 13)


derive.fautes = {'exposant': "(S_g/1,75)^(1/3) au lieu de la racine carrée",
                 'accel': "accélération latérale ∝ p²"}
derive.titre = "Dérive gyroscopique en √S_g (manuel, Spin Drift)"
derive.ancres = [
    (MANUEL, r"\Delta z_{\mathrm{spin}} = 1.25 \cdot 2.95\,\sqrt{S_g/1.75} \cdot t^{1.83}"),
    (MANUEL, r"the lateral acceleration from the yaw of repose is proportional to the spin rate $p$, the rate "
             r"of spin decay does not depend on $p$, and $S_g \propto p^2$: drift is therefore exactly "
             r"proportional to $\sqrt{S_g}$"),
    (MANUEL, r"which equals it at $S_g = 1.75$ ($1.75 + 1.2 = 2.95$)"),
    (MANUEL, r"changes match bullets at $S_g$ 1.5--2.2 by less than 3\,\%"),
    (MANUEL, r"$S_g \approx 3.8$, drifts 13\,\% less than Litz's form predicts"),
]


# --- 6. Bilan d'erreurs : sommes quadratiques ----------------------------------------------

def bilan(faute=None):
    R = sp.Rational
    vent = [R(147, 10), R(63, 10)]                                   # vitesse, direction
    vertical = [R(31, 10), R(58, 10), R(7, 10), R(29, 10), R(28, 10)]  # V0, CB, saut, temp., distance

    def somme(xs):
        return sum(xs) if faute == 'lineaire' else sp.sqrt(sum(x**2 for x in xs))

    yield ("vent, vitesse et direction : √(14,7² + 6,3²) → 16 pouces", round(float(somme(vent))) == 16)
    yield ("sources verticales : √(3,1² + 5,8² + 0,7² + 2,9² + 2,8²) → 8 pouces",
           round(float(somme(vertical))) == 8)
    sans = vertical[:-1] + [R(14)]
    yield ("sans télémètre, la distance à 14 pouces : total vertical → 16", round(float(somme(sans))) == 16)
    v0, cb, _saut, temp, dist = vertical
    yield ("le CB en tête (5,8 > 3,1), puis vitesse, température, distance (3,1 ≥ 2,9 ≥ 2,8)",
           cb == max(vertical) and v0 >= temp >= dist)


bilan.fautes = {'lineaire': "somme des écarts au lieu de leur somme quadratique"}
bilan.titre = "Bilan d'erreurs : sommes quadratiques (manuel, tableau error_budget)"
bilan.ancres = [
    (MANUEL, r"Muzzle velocity & 10 fps & 3.1 & --- &"),
    (MANUEL, r"BC & 3\% & 5.8 & 3.0 &"),
    (MANUEL, r"Wind speed & 2 mph & 0.7 (jump) & 14.7 &"),
    (MANUEL, r"Wind direction & $10^{\circ}$ & --- & 6.3 &"),
    (MANUEL, r"Air temperature (density) & 10\,\degF & 2.9 & --- &"),
    (MANUEL, r"Range estimation & 5 yd & 2.8 & --- &"),
    (MANUEL, r"speed and direction together come to 16 inches (root sum of squares), against 8 inches for "
             r"all the vertical sources combined"),
    (MANUEL, r"it alone moves the impact 14 inches, and the vertical total reaches 16"),
    (MANUEL, r"followed by velocity, temperature and range, nearly equal (3.1, 2.9 and 2.8 inches)"),
]


# --- 7. Erreur de distance et loi de Rayleigh (leçon 1, manuel) ---------------------------

def distance(faute=None):
    R, dd, q, k, s, r, th = sp.symbols('R d q k sigma r theta', **P)
    a = sp.Function('a')
    ecart = (a(R + dd) - a(R)) * (1 if faute == 'facteur' else R)
    premier = sp.series(ecart, dd, 0, 2).removeO()
    yield ("R [a(R + d) − a(R)] ≈ R a'(R) d au premier ordre",
           nul(sp.simplify(premier.doit()) - R * sp.Derivative(a(R), R) * dd))
    densite = sp.exp(-q / 2) * (1 if faute == 'densite' else sp.Rational(1, 2))
    yield ("∫₀^{k²} ½ e^{−q/2} dq = 1 − e^{−k²/2}",
           nul(sp.integrate(densite, (q, 0, k**2)) - (1 - sp.exp(-k**2 / 2))))
    plan = sp.integrate(sp.integrate(sp.exp(-r**2 / (2 * s**2)) / (2 * sp.pi * s**2) * r, (r, 0, k * s)),
                        (th, 0, 2 * sp.pi))
    yield ("et c'est P(x² + y² ≤ k² σ²) pour deux écarts normaux indépendants de même σ",
           nul(plan - (1 - sp.exp(-k**2 / 2))))


distance.fautes = {'facteur': "écart de distance sans le facteur R",
                   'densite': "densité e^{−q/2} sans le ½"}
distance.titre = "Erreur de distance et loi de Rayleigh (leçon 1 ; manuel, éq. quadrature)"
distance.ancres = [
    (LECON1, r"\Delta Y &= R\,\bigl[\,a(R + d) - a(R)\,\bigr] \\ &\approx R\,a'(R)\,d"),
    (LECON1, r"P(q \le k^2) &= \int_0^{k^2} \tfrac12 e^{-q/2}\,dq \\ &= 1 - e^{-k^2/2}"),
    (MANUEL, r"the vertical miss is $R\,[a(R) - a(\hat{R})]$"),
    (MANUEL, r"$S_R = R\,|\mathrm{d}a/\mathrm{d}R|$"),
]


# --- 8. Rotation initiale -----------------------------------------------------------------

def rotation(faute=None):
    pas_pieds = sp.Integer(8) if faute == 'unites' else sp.Rational(8, 12)
    p0 = 2 * sp.pi * 2700 / pas_pieds
    yield ("2π × 2700/(8/12) = 2π × 4050", nul(p0 - 2 * sp.pi * 4050))
    yield ("≈ 25 447 rad/s", round(float(p0)) == 25447)
    yield ("≈ 243 000 tours par minute", nul(p0 / (2 * sp.pi) * 60 - 243000))


rotation.fautes = {'unites': "pas laissé en pouces"}
rotation.titre = "Rotation initiale (manuel, éq. initial_spin)"
rotation.ancres = [
    (MANUEL, r"p_0 = \frac{2\pi\,v_0}{\tau}"),
    (MANUEL, r"$p_0 = 2\pi \times 2700/(8/12) = 2\pi \times 4050 \approx 25{,}447\;\text{rad/s}$ "
             r"($\approx 243{,}000\;\text{RPM}$)"),
]


DEMONSTRATIONS = [lacet, miller, corrections, dynamique, derive, bilan, distance, rotation]


def ancres_absentes(demo, alterer=False):
    manquantes = []
    for chemin, extrait in demo.ancres:
        cherche = extrait + ' ⟂' if alterer else extrait
        if cherche not in texte(chemin):
            manquantes.append((chemin, extrait))
    return manquantes


def etapes(demo, faute=None):
    try:
        return [(nom, bool(ok)) for nom, ok in demo(faute)]
    except Exception as e:                     # une démonstration qui plante ne tient pas
        return [(f"exception : {type(e).__name__}: {e}", False)]


def verifier(verbose):
    echecs, n_etapes, n_ancres = 0, 0, 0
    for demo in DEMONSTRATIONS:
        res = etapes(demo)
        manq = ancres_absentes(demo)
        n_etapes += len(res)
        n_ancres += len(demo.ancres)
        ok = all(r for _, r in res) and not manq
        if verbose or not ok:
            print(f"{'OK ' if ok else 'ÉCHEC'} {demo.titre}")
            for nom, r in res:
                if verbose or not r:
                    print(f"   {'✓' if r else '✗'} {nom}")
            for chemin, extrait in manq:
                print(f"   ✗ ancre absente de {chemin} : « {extrait[:90]}{'…' if len(extrait) > 90 else ''} »")
                print("     le passage a été réécrit : relire la démonstration, puis mettre l'ancre à jour")
        echecs += not ok
    print(f"Démonstrations : {len(DEMONSTRATIONS)} démonstrations, {n_etapes} étapes, {n_ancres} ancres "
          f"dans le manuel et les leçons.")
    if echecs:
        print(f"  ÉCHEC — {echecs} démonstration(s) ne tiennent plus.")
        return 1
    print("  OK — toutes tiennent.")
    return 0


def selftest():
    muettes = []
    n = 0
    for demo in DEMONSTRATIONS:
        if not all(r for _, r in etapes(demo)):
            muettes.append(f"{demo.titre} : échoue SANS faute, l'autotest n'a pas de sens")
            continue
        for faute, description in demo.fautes.items():
            n += 1
            if all(r for _, r in etapes(demo, faute)):
                muettes.append(f"{demo.titre} : la faute « {description} » passe inaperçue")
        if not ancres_absentes(demo, alterer=True):
            muettes.append(f"{demo.titre} : une ancre altérée passe inaperçue")
    if muettes:
        print("Autotest : ÉCHEC — le contrôle ne voit pas :")
        for m in muettes:
            print("  -", m)
        return 1
    print(f"Autotest : {n} fautes injectées dans {len(DEMONSTRATIONS)} démonstrations, toutes vues ; "
          f"ancres altérées vues. OK.")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--verbose', action='store_true')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    sys.exit(selftest() if a.selftest else verifier(a.verbose))


if __name__ == '__main__':
    main()
