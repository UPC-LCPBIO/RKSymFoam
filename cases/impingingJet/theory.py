#!/usr/bin/env python3
"""Deposition flux on the axis from the convection-diffusion equation, independent
of the particle solver. theory.py runs a sensitivity study.

Near the axis the concentration c depends only on the height, so that

    d/dy [ D0 f1 (dc/dy + F c/kT) + f12 w c ] = 2 f3 s c,    c = 0 at contact,

with w the velocity towards the wall, s = Ur/r and F the force towards the wall.
The coefficients are those of ColloidTransport.H.
"""
import json, math
import numpy as np

KT = 1.380649e-23*295.15
MU, RHOF, RHOP = 9.565e-07*997.8, 997.8, 1055.0
HAMAKER, LAMBDA, CONTACT = 1e-20, 1e-7, 1e-9


def D0(d):
    return KT/(3*math.pi*MU*d)


def flux(d, beta, gamma, A=HAMAKER, rhop=RHOP, contact=CONTACT, wall=True, n=4000,
         f2max=3.23):
    """Returns the flux/C0 [m/s], the heights and the concentration"""
    a = 0.5*d
    Dinf = D0(d)
    top = 12*(Dinf/beta)**(1/3) + 10*a
    h = np.geomspace(contact, top, n + 1)        # nodes, gap
    hf = 0.5*(h[1:] + h[:-1])                    # faces between them

    def coef(h):
        y, H = a + h, h/a
        q = a/y
        if wall:
            f1 = (6*H*H + 2*H)/(6*H*H + 9*H + 2)
            f3, f12 = 1 - 5/16*q**3, 1 - q**f2max
        else:
            f1, f3, f12 = 1, 1, 1
        w = beta*y**2*(1 - gamma*y)
        s = beta*y - 1.5*beta*gamma*y**2
        g = 14*h/LAMBDA
        F = (rhop - RHOF)*math.pi/6*d**3*9.81 + A*a/6*(1 + 2*g)/(h*(1 + g))**2
        return Dinf*f1, F, f12*w, f3*s

    D, F, w, _ = coef(hf)
    s = coef(h)[3]
    dh = np.diff(h)
    pe = (D*F/KT + w)*dh/D                       # exponentially fitted fluxes
    B = lambda x: np.where(np.abs(x) < 1e-8, 1 - x/2, x/np.expm1(np.where(x == 0, 1, x)))
    up, dn = D/dh*B(-pe), D/dh*B(pe)             # flux to the wall = up c[i+1] - dn c[i]
    vol = 0.5*(h[2:] - h[:-2])
    lower, diag, upper = dn[:-1], -(up[:-1] + dn[1:]) - 2*s[1:-1]*vol, up[1:]
    rhs = np.zeros(n - 1)
    rhs[-1] = -upper[-1]                         # c = 1 at the top
    for i in range(1, n - 1):                    # Thomas algorithm
        m = lower[i]/diag[i-1]
        diag[i] -= m*upper[i-1]
        rhs[i] -= m*rhs[i-1]
    c = np.zeros(n + 1)
    c[-1] = 1
    for i in range(n - 2, -1, -1):
        c[i+1] = (rhs[i] - (upper[i]*c[i+2] if i < n - 2 else 0))/diag[i]
    return up[0]*c[1] - dn[0]*c[0], a + h, c


if __name__ == "__main__":
    import sys
    f = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "flow.json"))
    b, g = f["beta"], f["gamma"]
    # Point particle without wall effects or gravity: Levich's solution
    d = 1e-8
    exact = D0(d)*(b/(3*D0(d)))**(1/3)/math.gamma(4/3)
    test = flux(d, b, 0, A=0, rhop=RHOF, contact=1e-12, wall=False)[0]
    assert abs(test/exact - 1) < 0.005, "the solution differs from Levich's"
    print("Levich's solution reproduced within %.2f%%" % (100*abs(test/exact - 1)))
    print("beta %.4g gamma %.4g; flux/C0 in 1e-8 m/s" % (b, g))
    print("  d[um]  Levich   base  A*3   A/3  contact 2nm  f12=q^1.6  no wall  no gravity  rho 1040")
    for d in (0.2e-6, 0.5e-6, 1e-6, 2e-6):
        lev = D0(d)*(b/(3*D0(d)))**(1/3)/math.gamma(4/3)
        r = [flux(d, b, g, **k)[0] for k in (
            {}, dict(A=3e-20), dict(A=1e-20/3), dict(contact=2e-9), dict(f2max=1.6),
            dict(wall=False, A=0), dict(rhop=RHOF), dict(rhop=1040))]
        print("  %4.1f  %6.2f " % (d*1e6, lev*1e8) + " ".join("%8.2f" % (x*1e8) for x in r))
