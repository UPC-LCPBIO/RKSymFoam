"""Compare the velocity profile at t = 10 with the analytical Womersley solution
of du/dt = sin(omega t) + nu d2u/dy2 between walls at y = 0 and y = 1."""
import re
import numpy as np

nu, omega, t, nx = 0.17453292519943295, 2*np.pi, 10.0, 8


def vectors(name):
    text = open(name).read()
    text = text.split('boundaryField')[0]
    return np.array([[float(v) for v in m.split()] for m in
                     re.findall(r'\(([-\d.e+]+ [-\d.e+]+ [-\d.e+]+)\)', text)])


yf = np.unique(np.round(vectors('constant/polyMesh/points')[:, 1], 10))
y = 0.5*(yf[1:] + yf[:-1])
u = vectors('10/U')[:, 0].reshape(len(y), nx)[:, nx//2]

k = np.sqrt(1j*omega/nu)
exact = np.imag(np.exp(1j*omega*t)/(1j*omega)
                * (1 - np.cosh(k*(y - 0.5))/np.cosh(0.5*k)))

print('max |u| exact  :', abs(exact).max())
print('max error      :', abs(u - exact).max())
