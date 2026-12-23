"""Symbolic derivations of fundamental conservation laws in the Two-Body Problem"""

import sympy as sp

def _define_two_body_system() -> tuple:
    """Define symbolic state vectors and gravitational acceleration for the Two-Body Problem."""
    t = sp.symbols('t', real=True)
    mu = sp.symbols('mu', real=True, positive=True)
    
    x = sp.Function('x')(t)
    y = sp.Function('y')(t)
    z = sp.Function('z')(t)
    
    r_vec = sp.Matrix([x, y, z])
    r_norm = sp.sqrt(x**2 + y**2 + z**2)
    v_vec = r_vec.diff(t)

    acc_subs = {
        x.diff(t, 2): -mu*x/r_norm**3,
        y.diff(t, 2): -mu*y/r_norm**3,
        z.diff(t, 2): -mu*z/r_norm**3
    }
    
    return t, mu, r_vec, v_vec, r_norm, acc_subs

def prove_angular_momentum_conservation() -> sp.Matrix:
    """Prove symbolically that specific angular momentum h = r x v is conserved (dh/dt = 0)."""
    t, _, r_vec, v_vec, _, acc_subs = _define_two_body_system()
    
    h_vec = r_vec.cross(v_vec)
    dh = h_vec.diff(t).subs(acc_subs)
    
    return sp.simplify(dh)

def prove_specific_energy_conservation() -> sp.Expr:
    """Prove symbolically that specific mechanical energy E = v²/2 - mu/r is conserved (dE/dt = 0)."""
    t, mu, _, v_vec, r_norm, acc_subs = _define_two_body_system()
    
    energy = sp.Rational(1, 2)*v_vec.dot(v_vec) - mu/r_norm
    dE = energy.diff(t).subs(acc_subs)
    
    return sp.simplify(dE)

def orbital_radius_polar() -> sp.Expr:
    """Return the symbolic polar equation of a conic orbit r(nu)."""
    a, e = sp.symbols("a e", real=True, positive=True)
    nu = sp.symbols("nu", real=True)
    
    return a*(1 - e**2)/(1 + e*sp.cos(nu))

def derive_vis_viva() -> sp.Expr:
    """Prove symbolically that v² = r_dot² + (r * nu_dot)² equals mu * (2/r - 1/a)."""
    mu, a, e = sp.symbols("mu a e", real=True, positive=True)
    nu = sp.symbols("nu", real=True)

    r = orbital_radius_polar()
    h = sp.sqrt(mu*a*(1 - e**2))
    nu_dot = h/r**2
    r_dot = r.diff(nu)*nu_dot

    v_sq = r_dot**2 + (r*nu_dot)**2
    vis_viva_rhs = mu*(2/r - 1/a)

    return sp.simplify(v_sq - vis_viva_rhs)

if __name__ == '__main__':
    print('dh/dt =', prove_angular_momentum_conservation())
    print('dE/dt =', prove_specific_energy_conservation())
    print('r(nu) =', orbital_radius_polar())
    print('Vis-Viva residual =', derive_vis_viva())