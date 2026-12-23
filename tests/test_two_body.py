import sympy as sp
from orbital_sym.two_body import (
    prove_angular_momentum_conservation,
    prove_specific_energy_conservation,
    orbital_radius_polar,
    derive_vis_viva
)

def test_angular_momentum_conservation():
    assert prove_angular_momentum_conservation() == sp.Matrix([0, 0, 0])

def test_specific_energy_conservation():
    assert prove_specific_energy_conservation() == 0

def test_orbital_radius_circular_limit():
    r = orbital_radius_polar()
    a, e = sp.symbols("a e", real=True, positive=True)
    assert r.subs(e, 0) == a

def test_vis_viva_derivation():
    assert derive_vis_viva() == 0