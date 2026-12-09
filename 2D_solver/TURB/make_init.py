#!/usr/bin/env python3
"""init.dat for TURB: an incompressible 2D-turbulence field plus its pseudo-sound dilatational velocity
(Ristorcelli & Blaisdell, Phys. Fluids 9, 4, 1997, "IC3") with an isentropic enthalpy closure.

    python3 make_init.py RST [OUT]      (OUT defaults to init.dat next to this script)

RST is an ns2d restart (int32 nx, ny; float64 t; complex128 vorticity coefficients [kx][ky]). N, mach, uref,
rho0, nu, fric, f0, kfx, kfy are read from mod_globals.f90 next to this script. Steps (spectral, N x N):
 1. v: the solenoidal velocity of RST, truncated to |k| < N/2
 2. h1 = p1 / rho0 with laplacian p1 = -rho0 d_i d_j (v_i v_j); dp1/dt from the forced incompressible dv/dt
 3. d = div u from the pressure equation (with the viscous heating and conduction of v)
 4. u = v + grad phi, laplacian phi = d
 5. h = hc + h', laplacian h' = -d_i (u_j d_j u_i); rho = A h^(1/(gamma-1)), p = (gamma-1)/gamma rho h,
    with hc and A from <rho> = rho0 and <p> = p0
Output: raw float64 interior conservatives [rho, rho u, rho v, rho E] (x fastest) and OUT.txt (t= step= N=),
read by set_init (io_raw).
"""
import os
import re
import sys

import numpy as np

G, PR = 1.4, 0.71
HERE = os.path.dirname(os.path.abspath(__file__))


def globals_of(path):
    s = open(path).read()
    val = {}
    for k in ("N", "mach", "uref", "rho0", "nu", "fric", "f0", "kfx", "kfy"):
        m = re.search(rf"::\s*{k}\s*=\s*([-0-9.eEdD+]+)", s)
        val[k] = float(m.group(1).replace("d", "e").replace("D", "e"))
    return val


def isentropic_state(hp, h0, rho0):
    """(rho, h) with h = hc + hp, rho = A h^n (n = 1/(gamma-1)), <rho> = rho0, <p> = p0 (Newton in hc)."""
    n = 1 / (G - 1)
    lo = -float(hp.min())
    hc = max(h0, lo * 1.0001)
    for _ in range(100):
        h = hc + hp
        a0, a1 = np.mean(h**n), np.mean(h ** (n + 1))
        f = a1 / a0 - h0
        df = (n + 1) * a0 / a0 - a1 * n * np.mean(h ** (n - 1)) / a0**2
        hn = hc - f / df
        hc = hn if hn > lo else 0.5 * (hc + lo)
        if abs(f) < 1e-15 * h0:
            break
    h = hc + hp
    if h.min() <= 0:
        sys.exit("h <= 0: no isentropic state (Mach number too high for this field); nothing written")
    rho = h**n
    rho *= rho0 / np.mean(rho)
    return rho, h


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    rst = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) == 3 else os.path.join(HERE, "init.dat")
    g = globals_of(os.path.join(HERE, "mod_globals.f90"))
    N, r0, nu = int(g["N"]), g["rho0"], g["nu"]
    c0 = g["uref"] / g["mach"]
    p0, h0 = r0 * c0 * c0 / G, c0 * c0 / (G - 1)

    # 1: solenoidal velocity on the N x N points, fields [i][j] = (x, y)
    with open(rst, "rb") as f:
        nx0, ny0 = np.frombuffer(f.read(8), dtype=np.int32)
        t = np.frombuffer(f.read(8), dtype=np.float64)[0]
        w0 = np.frombuffer(f.read(), dtype=np.complex128).reshape(nx0, ny0)
    w = np.zeros((N, N), complex)
    k0x = np.fft.fftfreq(nx0, 1.0 / nx0).astype(int)
    k0y = np.fft.fftfreq(ny0, 1.0 / ny0).astype(int)
    sel = np.abs(k0y) < N // 2
    for p in range(nx0):
        if abs(k0x[p]) < N // 2:
            w[k0x[p] % N, k0y[sel] % N] = w0[p, sel]
    kx = np.fft.fftfreq(N, 1.0 / N)[:, None]
    ky = np.fft.fftfreq(N, 1.0 / N)[None, :]
    k2 = kx**2 + ky**2
    k2[0, 0] = 1.0
    phys = lambda fh: np.real(np.fft.ifft2(fh)) * N * N  # noqa: E731
    spec = lambda f: np.fft.fft2(f) / (N * N)  # noqa: E731
    ddx = lambda f: phys(1j * kx * spec(f))  # noqa: E731
    ddy = lambda f: phys(1j * ky * spec(f))  # noqa: E731
    lap = lambda f: phys(-(kx**2 + ky**2) * spec(f))  # noqa: E731

    def inv_lap(f):
        h = -spec(f) / k2
        h[0, 0] = 0.0
        return phys(h)

    def press(a1, a2, b1, b2):  # laplacian x = -rho0 d_i d_j (a_i b_j), mean free
        h = -r0 * (kx * kx * spec(a1 * b1) + kx * ky * spec(a1 * b2 + a2 * b1) + ky * ky * spec(a2 * b2)) / k2
        h[0, 0] = 0.0
        return phys(h)

    psi = w / k2
    psi[0, 0] = 0.0
    u, v = phys(1j * ky * psi), phys(-1j * kx * psi)

    # 2: incompressible pressure and its time derivative (forced, with friction)
    p1 = press(u, v, u, v)
    x = np.arange(N) * 2 * np.pi / N
    X, Y = x[:, None], x[None, :]
    fx = g["f0"] * np.sin(g["kfx"] * X) * np.cos(g["kfy"] * Y)
    fy = -g["f0"] * (g["kfx"] / g["kfy"]) * np.cos(g["kfx"] * X) * np.sin(g["kfy"] * Y)
    p1x, p1y = ddx(p1), ddy(p1)
    ut = -(u * ddx(u) + v * ddy(u)) - p1x / r0 + nu * lap(u) + fx - g["fric"] * u
    vt = -(u * ddx(v) + v * ddy(v)) - p1y / r0 + nu * lap(v) + fy - g["fric"] * v
    p1t = 2 * press(u, v, ut, vt)

    # 3: divergence
    S11, S22, S12 = ddx(u), ddy(v), 0.5 * (ddy(u) + ddx(v))
    phi_v = 2 * r0 * nu * (S11**2 + S22**2 + 2 * S12**2)
    heat = (G - 1) * (phi_v - phi_v.mean())
    cond = (G - 1) * nu / PR * lap(p1)
    rho_v, h_v = isentropic_state(p1 / r0, h0, r0)
    d = (-(p1t + (u * p1x + v * p1y)) * rho_v / r0 + heat + cond) / (rho_v * (G - 1) * h_v)
    dh = spec(d)
    dh[0, 0] = 0.0
    dh[N // 2, :] = dh[:, N // 2] = 0.0

    # 4: dilatational velocity
    ph = inv_lap(phys(dh))
    U, V = u + ddx(ph), v + ddy(ph)

    # 5: enthalpy of the combined field, isentropic rho and p
    hp = inv_lap(-(ddx(U * ddx(U) + V * ddy(U)) + ddy(U * ddx(V) + V * ddy(V))))
    rho, h = isentropic_state(hp, h0, r0)
    p = (G - 1) / G * rho * h
    E = p / (G - 1) + 0.5 * rho * (U * U + V * V)
    sp = np.hypot(U, V)
    print(f"N = {N}, Mach {g['mach']}: Mach_rms {np.sqrt(np.mean(sp**2)) / c0:.4f}, "
          f"local Mach max {(sp / np.sqrt((G - 1) * h)).max():.4f}, p/p0 in [{p.min() / p0:.4f}, {p.max() / p0:.4f}]")
    np.stack([rho, rho * U, rho * V, E]).transpose(0, 2, 1).astype(np.float64).tofile(out)
    with open(out + ".txt", "w") as f:
        f.write(f"t={t:.17g} step=0 N={N}\n")
        f.write(f"make_init.py {os.path.basename(rst)} {g}\n")
    print(f"{out} written (t = {t:g})")


if __name__ == "__main__":
    main()
