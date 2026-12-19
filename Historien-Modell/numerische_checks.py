import numpy as np

c = 2.99792458e8

def wp_of(lam):
    kp = 2*np.pi/lam
    return kp, c*kp

# --- 1. exact retarded time for co-moving pair vs. brute-force root
def tret_formula(s, rho, beta):
    g2 = 1/(1-beta**2)
    return g2*(beta*s - np.sqrt(s**2 + rho**2/g2))

def tret_root(s, rho, beta):
    # observer at origin at t=0, source at (rho, s + beta t)
    f = lambda t: -t - np.sqrt(rho**2 + (s + beta*t)**2)
    lo, hi = -1e12, 0.0
    for _ in range(400):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)

beta = 1-1/(2*500**2)
for s, rho in [(1e-3, 0), (-1e-3, 0), (0, 1e-3), (-1e-3, 1e-3)]:
    print(f"s={s:+.0e} rho={rho:.0e}: formula={tret_formula(s,rho,beta):.6e} root={tret_root(s,rho,beta):.6e}")

# --- 2. hyperbolic motion: analytic retarded time via quadratic, check against bisection
def hyper_src(tau, a):
    return np.sinh(a*tau)/a, (np.cosh(a*tau)-1)/a   # t_s, z_s

def tret_hyper_quadratic(T, rho, Z, a):
    Zt = Z + 1/a
    A = Zt - T
    B = a*(T**2 - Zt**2 - rho**2 - 1/a**2)
    C = Zt + T
    roots = np.roots([A, B, C])
    best = None
    for w in roots:
        if abs(w.imag) > 1e-12 or w.real <= 0: continue
        tau = np.log(w.real)/a
        ts, zs = hyper_src(tau, a)
        if ts < T and (best is None or ts > best[0]):
            best = (ts, tau)
    return best

def tret_hyper_bisect(T, rho, Z, a):
    f = lambda tau: (T - hyper_src(tau, a)[0]) - np.sqrt(rho**2 + (Z - hyper_src(tau, a)[1])**2)
    lo, hi = -50/a, np.arcsinh(a*T)/a
    for _ in range(300):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    tau = 0.5*(lo+hi)
    return hyper_src(tau, a)[0], tau

a = 0.7
for (T, rho, Z) in [(2.0, 0.3, 1.5), (5.0, 1.0, 4.0), (1.0, 0.1, 0.2)]:
    q = tret_hyper_quadratic(T, rho, Z, a)
    b = tret_hyper_bisect(T, rho, Z, a)
    print(f"hyperbolic T={T} rho={rho} Z={Z}: quadratic tau={q[1]:.10f}  bisection tau={b[1]:.10f}")

# --- 3. conditioning: |g'(u)| in light-cone parametrization vs |f'(t)|
g = 500; b0 = np.sqrt(1-1/g**2)
for name, n in [("source behind (n=+z)", np.array([0,0,1.0])), ("side (n=x)", np.array([1.0,0,0])), ("source ahead (n=-z)", np.array([0,0,-1.0]))]:
    v = np.array([0,0,b0])
    ft = -(1 - n@v)
    gu = -(1 - n@v)/(1 - v[2])
    print(f"{name}: df/dt' = {ft:.3e}   dg/du = {gu:.3e}")

# --- 4. memory / cost estimates
lam = 100e-6
kp, wp = wp_of(lam)
for gam in [100, 500]:
    for L in [10e-9, 1e-6]:
        look = 2*gam**2*L/c            # s
        look_n = look*wp               # in 1/wp
        Tb = 2*np.pi*np.sqrt(2*gam)    # 1/wp
        nper = look_n/Tb
        knots = max(16*nper, 16)
        mem_pp = knots*7*8
        print(f"gamma={gam} L={L*1e9:.0f}nm: lookback={look*1e12:.3g} ps = {look_n:.3g}/wp, betatron periods={nper:.3g}, "
              f"knots/particle={knots:.0f}, mem/particle={mem_pp/1e3:.3g} kB, N=1e4: {mem_pp*1e4/1e9:.3g} GB, N=1e5: {mem_pp*1e5/1e9:.3g} GB")

# --- 5. Hermite interpolation error for harmonic betatron motion, cubic: |err| <= h^4/384 * max|x''''| = h^4 w^4 A /384
for ppp in [8, 16, 32]:
    h = 2*np.pi/ppp
    print(f"cubic Hermite, {ppp} knots/period: rel. error <= {h**4/384:.2e}; quintic: <= {h**6/46080:.2e}")
