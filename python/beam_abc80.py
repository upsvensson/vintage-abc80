#!/usr/bin/env python3
"""
Python port of the ABC80 beam program (TL1, TLNED, TLTROG, TLSIGMA, TABELL).

It follows the same steps as the original: loads, reactions, bending moment,
maximum deflection, and sizing of the section for a deflection limit or a
bending-stress limit. The screen graphics are replaced by a text table.

Units at the prompts:
  span and load positions   m   (the only lengths given in metres)
  section dimensions        mm
  forces                    N   (for spread loads: the total force of the load)
  E                         N/mm^2   (210000 for steel)
  stress                    N/mm^2
  deflection                mm
  moments                   Nm (shown); N*mm internally
  I                         mm^4
  W                         mm^3

The profile tables are stored as printed (I in cm^4, W in cm^3) and
converted to mm^4 and mm^3 when a profile is chosen.

Run:   python3 beam_abc80.py          (interactive)
       python3 beam_abc80.py --test   (checks against standard formulas)
"""

import math
import sys

# ----------------------------------------------------------------------------
# Profile tables, copied from the DATA lines in TABELL.txt.
# Each entry is (designation, I in cm^4, W in cm^3).

def _table(flat):
    return [(flat[i], flat[i + 1], flat[i + 2]) for i in range(0, len(flat), 3)]

C_PROFILES = _table([
    30, 6.39, 4.26, 40, 14.1, 7.05, 50, 26.4, 10.6, 65, 57.5, 17.7,
    80, 106, 26.5, 100, 206, 41.2, 120, 364, 60.7, 140, 605, 86.4,
    160, 925, 116, 180, 1350, 150, 200, 1910, 191, 220, 2690, 245,
    240, 3600, 300, 260, 4820, 371, 280, 6280, 448, 300, 8030, 535,
    320, 10870, 679, 350, 12840, 734, 400, 20350, 1020])

U_PROFILES = _table([
    30, 5.33, 2.68, 40, 6.68, 3.08, 50, 9.12, 3.75, 65, 14.1, 5.07,
    80, 19.4, 6.36, 100, 29.3, 8.49, 120, 43.2, 11.1, 140, 62.7, 14.8,
    160, 85.3, 18.3, 180, 114, 22.4, 200, 148, 27, 220, 197, 33.6,
    240, 248, 39.6, 260, 317, 47.7, 280, 399, 57.2, 300, 495, 67.8,
    320, 597, 80.6, 350, 570, 75, 400, 846, 102])

I_PROFILES = _table([
    80, 77.8, 19.5, 100, 171, 34.2, 120, 328, 54.7, 140, 573, 81.9,
    160, 935, 117, 180, 1450, 161, 200, 2140, 214, 220, 3060, 278,
    240, 4250, 354, 260, 5740, 442, 280, 7590, 542, 300, 9800, 653,
    320, 12510, 782, 340, 15700, 923, 360, 19610, 1090, 380, 24010, 1260,
    400, 29210, 1460, 450, 45850, 2040, 500, 68740, 2750, 550, 99180, 3610,
    600, 139000, 4630])

H_PROFILES = _table([
    80, 6.29, 3, 100, 12.2, 4.88, 120, 21.5, 7.41, 140, 35.2, 10.7,
    160, 54.7, 14.8, 180, 81.3, 19.8, 200, 117, 26, 220, 162, 33.1,
    240, 221, 41.7, 260, 288, 51, 280, 364, 61.2, 300, 451, 72.2,
    320, 555, 84.7, 340, 674, 98.4, 360, 818, 114, 380, 975, 131,
    400, 1160, 149, 450, 1730, 203, 500, 2480, 268, 550, 3490, 349,
    600, 4670, 434])

HEB_I_PROFILES = _table([
    100, 450, 90, 120, 864, 144, 140, 1509, 216, 160, 2492, 311,
    180, 3831, 426, 200, 5696, 570, 220, 8091, 236, 240, 11256, 938,
    260, 14919, 1150, 280, 19270, 1380, 300, 25166, 1680, 320, 30823, 1930,
    340, 36656, 2160, 360, 43193, 2400, 400, 57680, 2880, 450, 79887, 3550,
    500, 107176, 4290, 550, 136691, 4970, 600, 171041, 5700])

HEB_H_PROFILES = _table([
    100, 167, 33, 120, 318, 53, 140, 550, 79, 160, 889, 111,
    180, 1363, 151, 200, 2003, 200, 220, 2843, 258, 240, 3923, 327,
    260, 5135, 395, 280, 6595, 471, 300, 8563, 571, 320, 9239, 616,
    340, 9690, 646, 360, 10141, 676, 400, 11721, 781, 450, 10819, 721,
    500, 12624, 842, 550, 13077, 872, 600, 13530, 902])

PROFILE_FAMILIES = {
    "C": C_PROFILES,
    "U": U_PROFILES,
    "I": I_PROFILES,
    "H": H_PROFILES,
    "HE-B I": HEB_I_PROFILES,
    "HE-B H": HEB_H_PROFILES,
}

# ----------------------------------------------------------------------------
# Beam

class Beam:
    """kind = "cantilever" (fixed at the left end, free at the right)
       kind = "support"    (simply supported, supports at both ends)
       points: list of (F in N, a in m from the left end)
       spreads: list of (Q in N total, start in m, length in m)"""

    def __init__(self, kind, L_m, points, spreads):
        self.kind = kind
        self.L = L_m * 1000.0                                  # mm
        self.points = [(F, a * 1000.0) for F, a in points]     # a in mm
        self.spreads = [(Q, s * 1000.0, l * 1000.0) for Q, s, l in spreads]

    def reactions(self):
        """Simply supported: (left reaction N, right reaction N).
           Cantilever: (wall shear force N, wall moment N*mm)."""
        total = sum(F for F, _ in self.points) + sum(Q for Q, _, _ in self.spreads)
        moment = (sum(F * a for F, a in self.points)
                  + sum(Q * (s + l / 2) for Q, s, l in self.spreads))
        if self.kind == "support":
            right = moment / self.L
            return total - right, right
        return total, moment

    def bending_moment(self, x):
        """Bending moment at x (mm), sagging positive, in N*mm."""
        if self.kind == "support":
            r_left, _ = self.reactions()
            m = r_left * x
            for F, a in self.points:
                if x > a:
                    m -= F * (x - a)
            for Q, s, l in self.spreads:
                e = s + l
                if x <= s:
                    continue
                if x <= e:
                    m -= (Q / l) * (x - s) ** 2 / 2
                else:
                    m -= Q * (x - (s + l / 2))
            return m
        # Cantilever: the moment comes from the loads to the right of x.
        m = 0.0
        for F, a in self.points:
            if a > x:
                m -= F * (a - x)
        for Q, s, l in self.spreads:
            e = s + l
            p = max(x, s)
            if p < e:
                q = Q / l
                m -= q * ((e - x) ** 2 - (p - x) ** 2) / 2
        return m

    def moment_samples(self, n=2000):
        xs = [self.L * i / n for i in range(n + 1)]
        return xs, [self.bending_moment(x) for x in xs]

    def max_moment(self, n=2000):
        _, ms = self.moment_samples(n)
        return max(abs(m) for m in ms)

    def max_deflection(self, E, I, n=2000):
        """Largest deflection in mm, for E in N/mm^2 and I in mm^4.
           The curvature is integrated twice (trapezoid rule)."""
        EI = E * I
        h = self.L / n
        kappa = [self.bending_moment(self.L * i / n) / EI for i in range(n + 1)]
        theta = [0.0] * (n + 1)
        y = [0.0] * (n + 1)
        for i in range(1, n + 1):
            theta[i] = theta[i - 1] + h * (kappa[i - 1] + kappa[i]) / 2
            y[i] = y[i - 1] + h * (theta[i - 1] + theta[i]) / 2
        if self.kind == "support":
            # Both ends are supported, so remove the straight line
            # that keeps y = 0 at the right support.
            slope = y[n] / self.L
            y = [yi - slope * (i * h) for i, yi in enumerate(y)]
        return max(abs(v) for v in y)


# ----------------------------------------------------------------------------
# Sections (all in mm)

def round_solid(D):
    return math.pi * D ** 4 / 64, math.pi * D ** 3 / 32          # I, W

def rectangle(b, h):
    return b * h ** 3 / 12, b * h ** 2 / 6                        # I, W


# ----------------------------------------------------------------------------
# Input helpers

def ask_float(prompt, minimum=None, maximum=None, default=None):
    while True:
        text = input(prompt).strip().replace(",", ".")
        if text == "" and default is not None:
            return default
        try:
            v = float(text)
        except ValueError:
            print("  Please enter a number.")
            continue
        if minimum is not None and v < minimum:
            print(f"  The value must be at least {minimum}.")
            continue
        if maximum is not None and v > maximum:
            print(f"  The value must be at most {maximum}.")
            continue
        return v

def ask_choice(prompt, choices):
    while True:
        try:
            v = int(input(prompt).strip())
        except ValueError:
            print("  Please enter a whole number.")
            continue
        if v in choices:
            return v
        print(f"  Choose one of {sorted(choices)}.")


# ----------------------------------------------------------------------------
# Main program

def main():
    print("Beam program (Python port of the ABC80 program)\n")
    kind_choice = ask_choice("1 = cantilever (fixed at left end), "
                             "2 = simply supported: ", (1, 2))
    kind = "cantilever" if kind_choice == 1 else "support"
    L = ask_float("Span L (m): ", minimum=0.001)

    n_points = int(ask_float("Number of point loads: ", minimum=0, default=0))
    points = []
    for i in range(1, n_points + 1):
        F = ask_float(f"  Point load {i}: force (N): ")
        a = ask_float(f"  Point load {i}: distance from left end (m): ",
                      minimum=0, maximum=L)
        points.append((F, a))

    n_spreads = int(ask_float("Number of spread loads: ", minimum=0, default=0))
    spreads = []
    for i in range(1, n_spreads + 1):
        Q = ask_float(f"  Spread load {i}: total force (N): ")
        s = ask_float(f"  Spread load {i}: start, from left end (m): ",
                      minimum=0, maximum=L)
        l = ask_float(f"  Spread load {i}: length (m): ",
                      minimum=0.001, maximum=L - s)
        spreads.append((Q, s, l))

    E = ask_float("Modulus of elasticity E (N/mm^2) [210000 for steel]: ",
                  minimum=1, default=210000.0)

    beam = Beam(kind, L, points, spreads)
    r1, r2 = beam.reactions()
    if kind == "support":
        print(f"\nReactions: left {r1 / 1000:.3f} kN, right {r2 / 1000:.3f} kN")
    else:
        print(f"\nWall reaction: shear {r1 / 1000:.3f} kN, moment {r2 / 1e6:.3f} kNm")

    M_max = beam.max_moment()                       # N*mm
    print(f"Maximum bending moment: {M_max / 1000:.3f} Nm")

    print("\nBending moment along the beam:")
    xs, ms = beam.moment_samples(10)
    scale = M_max if M_max > 0 else 1.0
    for x, m in zip(xs, ms):
        bar = "#" * int(abs(m) / scale * 30)
        print(f"  x = {x / 1000:7.3f} m   M = {m / 1000:12.3f} Nm  {bar}")

    mode = ask_choice("\nSize the section by 1 = deflection limit, "
                      "2 = bending stress limit: ", (1, 2))
    d1 = beam.max_deflection(E, 1.0)                # deflection * I, mm^4
    if mode == 1:
        allowed = ask_float("Allowed deflection (mm): ", minimum=0.0001)
        I_req = d1 / allowed                        # mm^4
        W_req = None
        print(f"Required I = {I_req:,.0f} mm^4")
    else:
        allowed = ask_float("Allowed bending stress (N/mm^2): ", minimum=0.0001)
        W_req = M_max / allowed                     # mm^3
        I_req = None
        print(f"Required W = {W_req:,.0f} mm^3")

    print("\nSection type:")
    print("  1 = round bar (solid)")
    print("  2 = rectangle")
    print("  3 = profile from the table (C, U, I, H, HE-B I, HE-B H)")
    kind_sec = ask_choice("Choose: ", (1, 2, 3))

    if kind_sec == 1:
        if I_req is not None:
            D = math.ceil((64 * I_req / math.pi) ** 0.25)
        else:
            D = math.ceil((32 * W_req / math.pi) ** (1 / 3))
        I, W = round_solid(D)
        label = f"round bar, diameter {D} mm"

    elif kind_sec == 2:
        print("  a = square, b = height/breadth ratio k, c = fixed breadth")
        opt = input("Choose a, b or c: ").strip().lower()
        if opt == "c":
            b = ask_float("Breadth (mm): ", minimum=0.001)
            if I_req is not None:
                h = math.ceil((12 * I_req / b) ** (1 / 3))
            else:
                h = math.ceil((6 * W_req / b) ** 0.5)
            k = h / b
        else:
            k = 1.0 if opt != "b" else ask_float("Height/breadth ratio k: ", minimum=0.001)
            if I_req is not None:
                b = math.ceil((12 * I_req / k ** 3) ** 0.25)
            else:
                b = math.ceil((6 * W_req / k ** 2) ** (1 / 3))
            h = math.ceil(k * b)
        I, W = rectangle(b, h)
        label = f"rectangle, breadth {b} mm, height {h} mm"

    else:
        print("  Families: " + ", ".join(PROFILE_FAMILIES))
        fam = input("Choose a family: ").strip()
        if fam not in PROFILE_FAMILIES:
            print("Unknown family.")
            return
        chosen = None
        for name, I_cm4, W_cm3 in PROFILE_FAMILIES[fam]:
            if I_req is not None and I_cm4 * 1e4 >= I_req:
                chosen = (name, I_cm4, W_cm3)
                break
            if W_req is not None and W_cm3 * 1e3 >= W_req:
                chosen = (name, I_cm4, W_cm3)
                break
        if chosen is None:
            print("No profile in this family is large enough.")
            return
        name, I_cm4, W_cm3 = chosen
        I, W = I_cm4 * 1e4, W_cm3 * 1e3
        label = f"{fam} profile {name}"

    stress = M_max / W
    deflection = d1 / I
    print(f"\nChosen section: {label}")
    print(f"  I = {I:,.0f} mm^4, W = {W:,.0f} mm^3")
    if mode == 1:
        stress_note = "not checked (no stress limit given)"
        defl_note = "OK" if deflection <= allowed else "too large"
    else:
        defl_note = "not checked (no deflection limit given)"
        stress_note = "OK" if stress <= allowed else "too high"
    print(f"  Bending stress: {stress:.1f} N/mm^2 ({stress_note})")
    print(f"  Deflection:     {deflection:.3f} mm ({defl_note})")


# ----------------------------------------------------------------------------
# Self-test against standard formulas

def run_tests():
    failures = 0

    def check(name, got, want, rel=0.005):
        nonlocal failures
        good = abs(got - want) <= rel * abs(want)
        if not good:
            failures += 1
        print(f"{'PASS' if good else 'FAIL'}  {name}: got {got:.5g}, expected {want:.5g}")

    E, I = 210000.0, 1e7
    b = Beam("support", 4.0, [(10000.0, 2.0)], [])
    check("simple support, point load at midspan, max moment (N mm)",
          b.max_moment(), 10000 * 4000 / 4)
    check("simple support, point load at midspan, deflection (mm)",
          b.max_deflection(E, I), 10000 * 4000 ** 3 / (48 * E * I))

    b = Beam("support", 4.0, [], [(10000.0, 0.0, 4.0)])
    check("simple support, uniform load, max moment (N mm)",
          b.max_moment(), 10000 * 4000 / 8)
    check("simple support, uniform load, deflection (mm)",
          b.max_deflection(E, I), 5 * 10000 * 4000 ** 3 / (384 * E * I))

    b = Beam("cantilever", 2.0, [(1000.0, 2.0)], [])
    check("cantilever, tip load, max moment (N mm)", b.max_moment(), 1000 * 2000)
    check("cantilever, tip load, deflection (mm)",
          b.max_deflection(E, 1e6), 1000 * 2000 ** 3 / (3 * E * 1e6))

    print("All tests passed." if failures == 0 else f"{failures} test(s) failed.")
    return failures


if __name__ == "__main__":
    if "--test" in sys.argv:
        sys.exit(1 if run_tests() else 0)
    main()
