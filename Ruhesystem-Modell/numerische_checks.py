import numpy as np

r_e = 2.8179403262e-15      # classical electron radius [m]
lam_C = 3.8615926796e-13    # reduced Compton wavelength [m]
alpha = 7.2973525693e-3
c = 2.99792458e8
mc2_MeV = 0.51099895

def params(lam_pe):
    kp = 2*np.pi/lam_pe
    Lam = kp*r_e
    wp = c*kp
    n_p = kp**2/(4*np.pi*r_e)
    return kp, Lam, wp, n_p

def gamma_from_p(p_MeV):
    return np.sqrt(1+(p_MeV/mc2_MeV)**2)

def disk2d(N, Lam, K):
    """2D Coulomb cluster in isotropic harmonic trap (continuum):
    sigma(r)=sigma0*sqrt(1-r^2/R^2), R^3 = 3 pi Lam N /(4K)."""
    R = (3*np.pi*Lam*N/(4*K))**(1/3)
    sigma0 = 3*N/(2*np.pi*R**2)
    # local triangular-lattice spacing a(r) = sqrt(2/(sqrt3 sigma(r)))
    r = np.linspace(0, R, 200001)[:-1]
    sig = sigma0*np.sqrt(1-(r/R)**2)
    a = np.sqrt(2/(np.sqrt(3)*sig))
    w = sig*2*np.pi*r
    a_mean = np.trapezoid(a*w, r)/np.trapezoid(w, r)
    a0 = np.sqrt(2/(np.sqrt(3)*sigma0))
    return R, a0, a_mean

print("=== 2D slice checks (S' electrostatics, K_perp = gamma(1+beta)/4) ===")
cases = [
    ("PRE2018 Fig4: p=100MeV/c N=1000 lam=100um", 100, 1000, 100e-6),
    ("PRE2018 Fig3/4: p=125MeV/c N=1000 lam=100um", 125, 1000, 100e-6),
    ("PRE2018 Fig4: p=25MeV/c N=1000 lam=100um", 25, 1000, 100e-6),
    ("PRE2018 Fig4: p=500MeV/c N=1000 lam=100um", 500, 1000, 100e-6),
    ("PRE2018 Fig4: p=125MeV/c N=4000 lam=100um", 125, 4000, 100e-6),
    ("PRE2018 Fig4: p=125MeV/c N=100 lam=100um", 125, 100, 100e-6),
    ("POP2017 params, exact LW: p=270MeV/c N=4000 lam=10.6um", 270, 4000, None),
]
for name, p, N, lam in cases:
    if lam is None:
        n_p = 0.005*2e21*1e6  # m^-3
        kp = np.sqrt(4*np.pi*n_p*r_e); lam = 2*np.pi/kp
    kp, Lam, wp, n_p = params(lam)
    g = gamma_from_p(p); b = np.sqrt(1-1/g**2)
    K = g*(1+b)/4
    R, a0, am = disk2d(N, Lam, K)
    print(f"{name}: lam={lam*1e6:.2f}um gamma={g:.1f}  R={R/kp*1e9:.2f} nm  a_center={a0/kp*1e9:.3f} nm  a_mean={am/kp*1e9:.3f} nm")

# POP2017 Darwin model: lab interaction Lam/2 instead of Lam/gamma, i.e. Lam' = Lam*gamma/2
n_p = 0.005*2e21*1e6; kp = np.sqrt(4*np.pi*n_p*r_e); Lam = kp*r_e
g = gamma_from_p(270); b = np.sqrt(1-1/g**2)
K = g*(1+b)/4
R, a0, am = disk2d(4000, Lam*g/2, K)
print(f"POP2017 Darwin-equivalent: diameter={2*R/kp*1e9:.1f} nm a_center={a0/kp*1e9:.3f} nm a_mean={am/kp*1e9:.3f} nm  (paper: 80 nm, ~10 A)")

print("\n=== two-particle checks ===")
kp, Lam, wp, n_p = params(100e-6)
for p in [25, 100, 500]:
    g = gamma_from_p(p); b = np.sqrt(1-1/g**2)
    d = (8*Lam/(g*(1+b)))**(1/3)/kp
    d18 = (4*Lam/g)**(1/3)/kp
    print(f"p={p}: d' (S')={d*1e9:.3f} nm, PRE2018 eq22={d18*1e9:.3f} nm")

print("\n=== time scales, lam=100um ===")
kp, Lam, wp, n_p = params(100e-6)
for g in [20, 200, 500]:
    Tperp = 2*np.pi*np.sqrt(2*g)/wp
    Tpar = 2*np.pi*np.sqrt(2)*g**1.5/wp
    xi_max = np.sqrt(2/g)
    print(f"gamma={g}: T_perp(lab)={Tperp*1e12:.2f} ps, T_par(lab,mu=1/g)={Tpar*1e9:.3f} ns, |xi_c|<{xi_max:.4f} k_p^-1 = {xi_max/kp*1e6:.2f} um")

print("\n=== kappa = a0*L' ===")
for xi_c in [0.01, 0.1, 1.0]:
    for L in [10e-9, 1e-6]:
        g = 500
        kap = abs(xi_c)/2*g*L*kp
        print(f"xi_c={xi_c} L={L*1e9:.0f} nm gamma={g}: kappa={kap:.3g}")

print("\n=== continuum density limit n_b = gamma^2 (1+beta)/2 n_p ===")
kp, Lam, wp, n_p = params(100e-6)
g = gamma_from_p(100)
print(f"lam=100um, p=100MeV/c: n_p={n_p:.3g} m^-3, gamma={g:.1f}, n_b,max={g**2*n_p:.3g} m^-3")
print(f"LPB2020 Fig5: 20000 e- in ~32 nm^3 -> {20000/32e-27:.3g} m^-3")

print("\n=== anisotropy / linear chain (Schiffer-type fit alpha_c = 2.53 N^-1.73) ===")
for g in [20, 100, 196, 500, 1000]:
    Nc = (2.53*g**2)**(1/1.73)
    print(f"gamma={g}: omega_perp/omega_par ~ {g}, chain stable for N < {Nc:.0f}")

print("\n=== rest-frame coupling and quantum parameters ===")
for lam, p in [(100e-6, 255), (100e-6, 10), (10.6e-6, 270)]:
    kp, Lam, wp, n_p = params(lam)
    g = gamma_from_p(p); b = np.sqrt(1-1/g**2)
    K = g*(1+b)/4
    # Coulomb energy per particle at Wigner-Seitz radius, prolate continuum density n'=K/(2 pi Lam)
    n_rest = K/(2*np.pi*Lam)
    a_ws = (3/(4*np.pi*n_rest))**(1/3)
    Ec = Lam/a_ws
    v_crit = np.sqrt(2*Ec/175)       # Gamma' = Ec/(v'^2/2) = 175
    # zero-point vs spacing, two-particle relative mode omega = sqrt(3K)
    d = (2*Lam/K)**(1/3)
    u0 = np.sqrt(lam_C*kp/(2*np.sqrt(3*K)))   # sqrt(hbar/(2 m omega)) in k_p^-1 units
    delta2 = (kp*lam_C)**(1/3)*g**(1/6)/(np.sqrt(2)*(4*alpha)**(2/3))
    print(f"lam={lam*1e6:.1f}um p={p}MeV/c g={g:.0f}: d'={d/kp*1e9:.2f} nm, a_ws'={a_ws/kp*1e9:.2f} nm, "
          f"Ec={Ec*0.511e6:.3f} eV, v'_crit(Gamma=175)={v_crit:.2e}, theta_crit={v_crit/g:.2e}, "
          f"eps_n(1um)={v_crit*1e-6*1e6:.2e} mm mrad, u0/d={u0/d:.3f}, delta(trap freq)={np.sqrt(delta2):.3f}")

# POP2017 dynamic run length in betatron periods
n_p = 0.005*2e21*1e6; kp = np.sqrt(4*np.pi*n_p*r_e)
g = gamma_from_p(270)
print(f"\nPOP2017: t=70/w_p vs betatron period 2pi sqrt(2 gamma)={2*np.pi*np.sqrt(2*g):.0f}/w_p -> {70/(2*np.pi*np.sqrt(2*g)):.2f} periods")
v2017 = g*1e-5
kp, Lam, wp, n_p = params(2*np.pi/kp)
