#!/usr/bin/env python3
"""Finite checks for two-term Weyl laws in Riemannian billiards.

Requires Python 3.8 or newer and only the standard library. The checks
cover selected exact identities, bounds and numerical examples. They
do not prove the microlocal or asymptotic results. All checks remain
active when Python optimization is enabled.
"""
from fractions import Fraction as Q
from itertools import product
from math import (acos, asin, cos, exp, expm1, fsum, factorial, isfinite, isqrt, pi, sin, sqrt)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def near(value, target, tolerance, label):
    require(isfinite(value) and abs(value - target) <= tolerance,
            "{}: got {!r}, expected {!r} +/- {}".format(
                label, value, target, tolerance))


def gauss_rule(count):
    """Gauss-Legendre nodes/weights on [-1,1], using the recurrence."""
    pairs = []
    for j in range(1, count + 1):
        x = cos(pi * (j - 0.25) / (count + 0.5))
        for _ in range(35):
            prev, curr = 1.0, x
            for n in range(2, count + 1):
                prev, curr = curr, ((2*n-1)*x*curr-(n-1)*prev)/n
            dp = count * (x * curr - prev) / (x*x-1)
            delta = curr / dp
            if abs(delta) < 5e-16:
                break
            x -= delta
        else:
            raise ArithmeticError("Legendre node did not converge")
        pairs.append((x, 2 / ((1-x*x) * dp*dp)))
    near(fsum(w for _, w in pairs), 2, 1e-13, "quadrature weights")
    return tuple(pairs)


RULE = gauss_rule(16)


def integrate(fun, left, right, parts=1):
    if right <= left:
        return 0.0
    r = (right-left)/(2*parts)
    return r * fsum(w * fun(left + (2*j+1+u)*r)
                    for j in range(parts) for u, w in RULE)


def check_focus_and_phases():
    # On a free leg of curvature +1, the two initial-value columns at
    # time pi give a singular position-versus-initial-speed block.
    # Two localized velocity impulses still span position and speed.
    near(sin(pi), 0, 2e-15, "position block at focus")
    def impulse(t):
        return sin(pi-t), cos(pi-t)
    a, b = impulse(pi/4)
    c, d = impulse(3*pi/4)
    near(a*d-b*c, 1, 2e-15, "two independent impulses")
    # Equal root sectors give complete cancellation for the first
    # seven repetitions, not for the eighth.
    roots = [complex(cos(j*pi/4), sin(j*pi/4)) for j in range(8)]
    for m in range(1, 33):
        near(abs(sum(z**m for z in roots)), 8 if m % 8 == 0 else 0,
             3e-13, "root sum")
    for z in roots[1:]:
        near((z/(1-z)).real, -0.5, 1e-15, "real Laplace endpoint")
        for u in (1e-7, 0.05, 1.0, 8.0):
            require(abs(z/(exp(u)-z)) <= 1/abs(1-z)+1e-14,
                    "uniform bound for nontrivial sectors")
    for t in (0.75, 1.0, 4*pi, 150.0):
        scaled = 1e-10/expm1(1e-10*t)
        require(0 < scaled <= 1/t, "positive sector bound")
        near(scaled, 1/t, 1e-10, "scaled Laplace endpoint")
    # Signature in the time/radial reduction, with exact rationals.
    for ft, ftt in product([Q(-8, 7), Q(-1), Q(-13, 4)],
                           [Q(-5), Q(0), Q(11, 3)]):
        r = -1 / ft
        det = r*ftt*0 - ft*ft
        require(r > 0 and 1+r*ft == 0 and det < 0, "saddle sign")
    print("PASS  Localized variation at a focus, trace saddle, weighted repetitions")


def warp(x):
    return 1+x*(1-x*x)


def curvature(x):
    return (1+2*x**3)/warp(x)**3


def analytic_time(u, b):
    c = cos(u)
    return u + b*(c-1) + b**3 * (2/3-c+c**3/3)


def integrate_jacobi(b, start_u, stop_u, n=900):
    # Use x = -b sin u, dt/du = a(x). State (Y, dY/dt, phi).
    # The initial zero can be placed strictly inside the free leg.
    s = sqrt(1-b*b)
    def vector(u, v):
        x = -b*sin(u)
        a = warp(x)
        return (a*v[1], -a*curvature(x)*v[0], s*a/(1-x*x))
    step = (stop_u-start_u)/n
    def plus(v, dv, scale):
        return tuple(a+scale*p for a, p in zip(v, dv))
    initial_angle = integrate(lambda u: s*warp(-b*sin(u))/(1-b*b*sin(u)**2),
                              0, start_u)
    v = (0.0, 1.0, initial_angle)
    for j in range(n):
        u = start_u + j*step
        p = vector(u, v)
        q = vector(u+step/2, plus(v, p, step/2))
        r = vector(u+step/2, plus(v, q, step/2))
        t = vector(u+step, plus(v, r, step))
        v = plus(v, (p[i]+2*q[i]+2*r[i]+t[i] for i in range(3)), step/6)
    return v


def check_mirror():
    # Section 3. Differentiate the meridian profile with respect to x.
    for j in range(-50, 51):
        x = Q(j, 50)
        a = warp(x)
        require(a > 0 and a-x*(1-3*x*x) == 1+2*x**3,
                "curvature numerator")
        require(a*a-1 == (1-x*x)*(2*x+x*x*(1-x*x)),
                "pole extension")

    # Figure 1 uses x=-b sin(u), dt/du=a(x), and angular speed
    # dphi/du = s/(1-x*x) - s*b*sin(u).  Independently integrate
    # this speed and recover the two mirror points in the projection.
    b = 0.32
    s = sqrt(1-b*b)
    def angle(u):
        return integrate(lambda v: s*warp(-b*sin(v))/(1-b*b*sin(v)**2),
                         0, u, 5)
    def projected(u):
        delta = s*b*(cos(u)-1)
        return (cos(u)*cos(delta)-s*sin(u)*sin(delta), -b*sin(u))
    for j in range(33):
        u = 2*pi*j/32
        y, x = projected(u)
        near(y, sqrt(1-x*x)*cos(angle(u)), 2e-13, "projected ray")
        require(abs(x) <= b and b < 0.4 < sqrt(0.5), "belt clearance")
    near(angle(2*pi), 2*pi, 2e-13, "full return")
    lo, hi = pi, 1.5*pi
    for _ in range(55):
        mid = (lo+hi)/2
        if angle(mid) < pi:
            lo = mid
        else:
            hi = mid
    y, x = projected((lo+hi)/2)
    near(y*y+x*x, 1, 1e-13, "second mirror hit")
    near(y, -0.98445, 5e-6, "plotted mirror coordinate")
    near(x, 0.17566, 5e-6, "plotted mirror height")
    print("PASS  Rational curvature and pole identities, folded ray in Figure 1")


def check_analytic():
    require(curvature(-0.96) < 0 < curvature(0), "sectional signs")
    errs = []
    for s in [0.065, 0.14, 0.365, 0.50, 0.82, 0.97, 0.9999999]:
        def x(u):
            return sqrt(1-s*s)*cos(u)
        time = integrate(lambda u: warp(x(u)), 0, pi, 48)
        angle = integrate(lambda u: s*warp(x(u))/(1-x(u)**2), 0, pi, 48)
        errs.extend([abs(time-pi), abs(angle-pi)])
    require(max(errs) < 4e-12, "turning-point time/angle")
    b = 1/30
    first_zero = b/5
    y_mid, _, phi_mid = integrate_jacobi(b, first_zero, pi/2)
    y_end, _, phi_end = integrate_jacobi(b, first_zero, pi)
    require(0 < phi_mid < phi_end < pi and y_mid > 0.9 and y_end < -0.02,
            "Jacobi zero strictly before next reflection")
    # Test the first variation at *fixed physical time* pi.
    def y_at_pi(tilt):
        lo, hi = pi-0.25, pi+0.25
        for _ in range(55):
            mid = (lo+hi)/2
            if analytic_time(mid, tilt) < pi:
                lo = mid
            else:
                hi = mid
        return integrate_jacobi(tilt, 0, (lo+hi)/2)[0]
    db = 1e-4
    slope = (y_at_pi(db)-y_at_pi(-db))/(2*db)
    near(slope, -4, 5e-7, "first variation Y(pi)")
    print("PASS  Analytic turns, max error {:.2e}, Jacobi slope {:.8f}, "
          "interior zero bracket".format(max(errs), slope))


def check_abel_monomials():
    # Input F=(1-y)^n. Product n*Beta(1/2,n)*Beta(1/2,n+1/2)/pi
    # must be one. Both beta factors below are rational after removing pi
    # from the second. Test the operator, not just one constant function.
    beta1, beta2_over_pi = Q(2), Q(1, 2)
    for n in range(1, 101):
        require(n*beta1*beta2_over_pi == 1, "Abel inversion normalization")
        beta1 *= Q(2*n, 2*n+1)
        beta2_over_pi *= Q(2*n+1, 2*n+2)
    print("PASS  100 exact Abel inverse/forward monomial identities")


H = 1/16


def cutoff(y):
    if y <= H:
        return 1.0, 0.0
    if y >= 2*H:
        return 0.0, 0.0
    p, q = 1/(2*H-y), 1/(y-H)
    z = p-q
    if abs(z) > 50:
        return (0.0 if z > 0 else 1.0), 0.0
    chi = 1/(1+exp(z))
    return chi, -chi*(1-chi)*(p*p+q*q)


def base_prime(y):
    chi, cp = cutoff(y)
    if y < 1e-7:
        return 1/3 + 3*y/10 + 15*y*y/56
    z = sqrt(y)
    return chi * (z/sqrt(1-y)-asin(z))/(z**3) + cp * (2*asin(z)/z)


def radial_intervals(x):
    # Break the y=x+u^2 interval into panels near the sharp transition.
    # Avoid subtracting nearly equal floating numbers at an endpoint.
    if x >= 2*H:
        return
    low = 0.0
    for end in (H, 1.35*H, 1.44*H, 1.5*H, 1.56*H, 1.65*H, 2*H):
        if end > x:
            high = sqrt(end-x)
            yield low, high
            low = high


def base_B(x):
    return (-2/pi)*fsum(integrate(lambda u: base_prime(x+u*u), a, b, 2)
                         for a, b in radial_intervals(x))


def check_radial():
    # Independently integrate the angle produced by the reconstructed
    # metric in Section 7. Remove its lower square root using r^2=s^2+u^2.
    errors = []
    for s in (0.04, 0.105, 0.19, 0.244, 0.267, 0.306, 0.32, 0.37, 0.7):
        recovered = 2*acos(s) + 2*s*fsum(
            integrate(lambda u: base_B(s*s+u*u), a, b, 3)
            for a, b in radial_intervals(s*s))
        expected = 2*acos(s) + 2*asin(s)*cutoff(s*s)[0]
        errors.append(abs(recovered-expected))
    require(max(errors) < 1e-7, "numerical Abel round trip {}".format(errors))
    values = [1+x*base_B(x) for x in (j*2*H/80 for j in range(81))]
    require(min(values) > 0.95 and max(values) > 1.05 and
            values[0] == values[-1] == 1, "positive nonflat radial profile")
    print("PASS  Reintegrated flight angles, max error {:.2e}, "
          "sampled radial range {:.5f} to {:.5f}".format(
              max(errors), min(values), max(values)))


def check_cantor():
    # Exact lengths of level-n intervals for the unit fat Cantor set.
    interval_length = Q(1)
    removed = Q(0)
    for n in range(1, 41):
        gap = Q(1, 4**n)
        interval_length = (interval_length-gap)/2
        removed += 2**(n-1)*gap
        require(interval_length > 0 and 2**n*interval_length+removed == 1,
                "fat Cantor mass balance")
        require(removed == Q(1, 2)*(1-Q(1, 2**n)), "finite measure formula")
    # A finite list exactly models the truncation. Check all adjacent
    # digit increments independently against the gap integral in Section 7.
    size = 10
    q = [Q(1, 2**(n*n+3*n)) for n in range(1, size+1)]
    tails = [sum(q[j+1:], Q(0)) for j in range(size)]
    gap_mass = [a-t for a, t in zip(q, tails)]
    require(min(gap_mass) > 0, "separation")
    words = list(product((-1, 1), repeat=size))
    sums = [sum((j*a for j, a in zip(w, q)), Q(0)) for w in words]
    running = Q(0)
    for i in range(1, len(words)):
        j = next(j for j, (left, right) in enumerate(zip(words[i-1], words[i]))
                 if left != right)
        running += gap_mass[j]
        require(sums[i]-sums[0] == 2*running, "gap-to-time change")
    for n in range(1, size+1):
        jump = sum(2**(j+1)*gap_mass[j] for j in range(n))
        claimed = 2*sum(q[:n])-2*(2**n-1)*tails[n-1]
        require(jump == claimed, "partial variation")
    # Direct averaging versus the product expression, including phases
    # for which a naive large-frequency floating evaluation is inaccurate.
    for frequency in (Q(1, 13), Q(2**17, 113), Q(2**80, 101)):
        def trig(x):
            return cos(2*pi*float((frequency*x) % 1))
        direct = fsum(trig(v) for v in sums)/len(sums)
        predicted = 1.0
        for v in q:
            predicted *= trig(v)
        near(direct, predicted, 5e-14, "finite cosine product")
    # A rigorous tail bound for all phases after N using the largest
    # subsequent ratio, no trigonometric reduction of huge arguments.
    for n in range(1, 45):
        denom = 2**(n*n+3*n)
        require(all(denom % 2**(j*j+3*j) == 0 for j in range(1, n+1)),
                "dyadic synchronization")
        ratio = Q(1, 2**(2*n+4))
        require(Q(44, 7) * ratio/(1-ratio) < 7*ratio, "tail bound")
    print("PASS  Exact Cantor masses, 1023 adjacent digit jumps, "
          "Fourier product and recurrence")


def check_coupled_gaps():
    # Exact truncations of the three coupled gap arrays in Section 8.
    size = 24
    shared = [1+Q((11*n) % 17, 32) for n in range(1, size+1)]
    require(all(1 <= x <= Q(3, 2) for x in shared), "shared draws")
    rows = []
    for power in (4, 2, 1):
        def ceil_root(n):
            a = n
            for _ in range({1: 0, 2: 1, 4: 2}[power]):
                a = isqrt(a)
            return a + (a**power < n)
        r = [Q(1, 64**n * ceil_root(factorial(n)))
             for n in range(1, size+1)]
        w = [a*b for a, b in zip(r, shared)]
        q = [w[n]+sum(2**(j-n-1)*w[j] for j in range(n+1, size))
             for n in range(size)]
        for n in range(size):
            require(q[n]-sum(q[n+1:]) == w[n], "inverse gap transform")
            require(r[n] <= q[n] <= Q(3, 2)*Q(63, 62)*r[n] < 2*r[n],
                    "conditional interval enclosure")
            if n:
                require(64*r[n] <= r[n-1], "factorial scale ratio")
        rows.append((r, w))
    for r, w in rows[1:]:
        for n in range(size):
            require(w[n]/rows[0][1][n] == r[n]/rows[0][0][n],
                    "cancellation of the common gap factor")
    print("PASS  Three coupled scales, 72 exact gap inversions and common ratios")


def check_approximation_and_deletions():
    # A finite pigeonhole search with q_j in [r_j, 2 r_j], r_j=16^(-j).
    # Only finite box and tail inequalities are tested here.
    def distance(x):
        return min(x % 1, (-x) % 1)
    for n in (1, 2, 3):
        r_next = Q(1, 16**(n+1))
        q = [Q(13+j, 12*16**j) for j in range(1, n+1)]
        boxes = 1
        while (2*(boxes+1))**n*r_next <= 1:
            boxes += 1
        seen = {}
        for k in range(boxes**n+1):
            cell = tuple(int(boxes*((k*x) % 1)) for x in q)
            if cell in seen:
                step = k-seen[cell]
                break
            seen[cell] = k
        else:
            raise ArithmeticError("pigeonhole search failed")
        require(1 <= step <= boxes**n and
                max(distance(step*x) for x in q) <= Q(1, boxes),
                "simultaneous approximation")
        require(step*2*r_next*Q(16, 15) <= Q(3, 2**n), "phase tail")
    # In units of pi retain equality at the large-residue cutoff.
    for l in range(1, 13):
        xs = [Q(n, 48*l) for n in range(-103, 104)]
        small = [x for x in xs if distance(x) <= Q(1, 2*l)]
        energy = sum(distance(x)**2 for x in xs)
        require(len(xs)-len(small) <= (2*l)**2*energy, "deletion count")
        require(all(distance(l*x) == l*distance(x) for x in small),
                "no wrap after deletion")
        require(sum(distance(l*x)**2 for x in xs) >=
                l*l*sum(distance(x)**2 for x in small), "retained energy")
    print("PASS  Finite box recurrence, deletion counts and residue multiplication")


def check_periodized_step():
    # For a unit lattice the tent density (1-|s|)_+ has periodization one.
    # This finite model checks signs and endpoints of the sawtooth identity.
    def step(x, endpoint):
        if x == 0:
            return endpoint
        return (1 if x < 0 else -1)*max(Q(0), 1-abs(x))**2/2
    for n in range(97):
        u = Q(n, 97)
        for endpoint in (Q(-1, 2), Q(1, 2)):
            value = sum(step(j-u, endpoint) for j in (-1, 0, 1, 2))
            require(value == (Q(1, 2)-u if n else endpoint),
                    "sawtooth orientation")
    print("PASS  Exact periodized step and both one-sided endpoint conventions")


def check_cluster_phases():
    # The affine shift used in the common-window construction encodes
    # all eighth roots. Evaluate its first 48 terms in exact arithmetic.
    exp_list = [n*n+3*n for n in range(1, 49)]
    encoded = 123 + sum(Q(n % 8, 8 << b) for n, b in enumerate(exp_list, 1))
    residues = set()
    for n, b in enumerate(exp_list[:-1], 1):
        main = Q(n % 8, 8)
        rest = (encoded * (1 << b)) % 1 - main
        require(0 <= rest < Q(1, 1 << (2*n+3)), "eighth-root coding tail")
        residues.add(main)
    require(len(residues) == 8, "incomplete phase sweep")
    # Independently compare a smooth Gaussian on the frequency comb
    # and its Fourier series. This detects the sign of arg(u) in (6.5).
    for t in (2.7, 2*pi, 8.1):
        center, width = 0.37, 0.65
        for phase in (0, pi/4, -pi/2, 3*pi/4):
            comb = 2*pi/t * fsum(
                exp(-0.5*(((2*pi*j-phase)/t-center)/width)**2)
                for j in range(-25, 26))
            series = sqrt(2*pi)*width * fsum(
                cos(m*(phase+t*center))*exp(-0.5*(width*t*m)**2)
                for m in range(-25, 26))
            near(comb, series, 1e-13, "frequency comb sign/weight")
    print("PASS  Eighth-root subsequences and translated spectral comb")


def main():
    check_focus_and_phases()
    check_mirror()
    check_analytic()
    check_abel_monomials()
    check_radial()
    check_cantor()
    check_coupled_gaps()
    check_approximation_and_deletions()
    check_periodized_step()
    check_cluster_phases()
    print("All finite checks passed. The analytic proofs require mathematical review.")


if __name__ == "__main__":
    main()
