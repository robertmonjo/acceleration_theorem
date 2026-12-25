"""Conformal deformation of the coasting metric: local jets and CC diagnostic."""
from pathlib import Path
import csv
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

z, x, b, m = sp.symbols("z x b m", real=True)
x_z = z + (b-sp.Rational(1,2))*z**2
age = 1-x+(sp.Rational(1,2)+m)*x**2
assert sp.expand(age.subs(x,x_z)).coeff(z,2) == m-b+1
assert sp.expand(x_z).coeff(z,2) == b-sp.Rational(1,2)
u = sp.symbols("u", positive=True)
assert sp.integrate(b*(2*u-1),(u,0,1)) == 0
assert sp.integrate(-2*b*(1-u),(u,0,1)) == -b

# Conditional power-class contact value from the companion theorem.
B = 1/9+1/(2*np.pi)

def log_redshift(chi, beta):
    return chi-beta*chi**2*(2*np.exp(-chi)-1)

def cc_shape(redshift, beta):
    chi = brentq(lambda r: log_redshift(r,beta)-np.log1p(redshift),
                 0, np.log1p(redshift)+2)
    endpoint = np.exp(-chi)
    log_z_derivative = 1+2*beta*chi*(1+(chi-2)*endpoint)
    age_derivative = -endpoint*np.exp(beta*chi**2*(2*endpoint-1))
    age_derivative += quad(lambda v: 2*beta*chi*(2*v-1)
                           *np.exp(beta*chi**2*(2*v-1)),
                           0, endpoint, epsabs=1e-12)[0]
    assert log_z_derivative > 0 and age_derivative < 0
    return -log_z_derivative/age_derivative

assert abs(cc_shape(0,B)-1) < 1e-12
assert abs((cc_shape(1e-5,B)-1)/1e-5-(1-2*B)) < 1e-4
assert abs(cc_shape(1,0)-2) < 1e-12
root = Path(__file__).resolve().parents[1]
with open(root/"data/cc_chronometers.csv",encoding="utf-8") as f:
    rows = list(csv.DictReader(f))
redshifts = np.array([float(r["z"]) for r in rows])
observed = np.array([float(r["H"]) for r in rows])
cov = np.loadtxt(root/"data/cc_covariance.csv",delimiter=",")
assert cov.shape == (len(rows),len(rows))

def fit(shape):
    weights = np.linalg.solve(cov,shape)
    norm = shape@weights
    h0 = observed@weights/norm
    residual = observed-h0*shape
    return h0, norm**(-.5), residual@np.linalg.solve(cov,residual)

def preserving_shape(redshift, c1):
    chi = np.log1p(redshift)
    # Age/age0 = exp(-chi) * integral_0^1 exp(-2*c1*chi^2*(1-v)) dv.
    derivative = quad(lambda v: -np.exp(-chi-2*c1*chi**2*(1-v))
                      *(1+4*c1*chi*(1-v)),0,1,epsabs=1e-12)[0]
    return -1/derivative

assert abs(preserving_shape(0,B)-1) < 1e-12
assert abs((preserving_shape(1e-5,B)-1)/1e-5-(1-2*B)) < 1e-4

for name,beta in [("coasting",0),("conformal example",B)]:
    shape = np.array([cc_shape(r,beta) for r in redshifts])
    h0, error, chi2 = fit(shape)
    print(f"{name}: H0 = {h0:.6f} +/- {error:.6f}; chi2 = {chi2:.6f}")
h0, error, chi2 = fit(np.array([preserving_shape(r,B) for r in redshifts]))
print(f"distance-preserving example: H0 = {h0:.6f} +/- {error:.6f}; chi2 = {chi2:.6f}")
print("local jets and clock identity: ok")
