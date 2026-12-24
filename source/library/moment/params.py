# %%
"""The config -> rescaled model pipeline: the one owner of the ``scale`` rule.

``scale = s`` is a numerical device (never physics): it rescales time and energy
so the solver works with O(1) numbers.  The rule is dimensional —

    energies                  x s :  wC, Delta, epsilon, lambd, wB
    inverse temperature      / s :  beta
    dimensionless, unchanged      :  anharmon (a), theta_B

The quartic coefficient is **dimensionless**: ``H_B`` carries
``(1/4) w_j a^2 q_j^4`` with ``q`` dimensionless, so ``w_j -> s w_j`` already
scales the quartic term and ``a`` must not move.  Equivalently the relative
frequency shift ``3 a^2 <q^2> = (3 a^2 / 2) coth(beta w / 2)`` is invariant under
the rescale — both factors are.  Scaling ``a`` by ``s`` (what this pipeline did
before 2026-12-17, with the former ``s = 0.25``) puts ``a^2 s^2`` into the
stored anharmonic moments: for ``A-base_line`` that was ``0.0117`` against the
manuscript's ``a^2 = 0.1867``, a 16-fold weaker quartic term whose result would
also have depended on ``s`` at all.

Stored quantities follow the same powers: the archived moments are indexed
``Omega_k`` with ``k = 0 .. N-1`` and scale as ``s^(k+1)`` (equivalently
``Omega_n -> s^n Omega_n`` for moment order ``n >= 1``), kernels
``theta_n, eta_n -> s^(n+2) (...)``, and the solver divides them back.

Because ``s`` is only a numerical unit, its value must not depend on the
truncation order a run happens to use (changing ``Pade_m``/``Pade_n`` must reuse
the same archived moments and the same unit).  The shipped configs therefore use
a **parameter-only** calibration,

    scale = 0.01 * (4 / wC) = 0.04 / wC,

i.e. ``0.01`` for the ``wC = 4`` base line; the scenarios that change the bath
cutoff carry the corresponding relative YAML factor (``"/2"``, ``"*2"``) and
the configuration itself stays comment-free.  Judged on the worst case among the four cases, this keeps the stored
largest moment O(1) near the 25-moment budget and the elementwise Padé systems
build for every production pair on all seven configs (measured: zero singular
pairs on the admissible ``m, n >= 3`` ladder, ``check_scale.py``; the extreme
``m = 2``, ``m+n >= 21`` ``qah`` tail on B/D can be singular).  If a much higher
order ever needs preconditioning, that belongs inside the Padé solve, never in
the archived ``scale``.
"""
import mpmath as mp

from qutils import parse_coeffs, spin_boson

# %%


def rescaled(params):
    """The model of one config in the rescaled units of ``moments.py``."""
    rescale = params["scale"]
    beta = params["beta"] / rescale
    wC, Delta, epsilon, lambd, wB = (params[k] * rescale
                                     for k in ("wC", "Delta", "epsilon",
                                               "lambd", "wB"))
    anharmon = float(params["anharmon"] * mp.sqrt(7 / 6))
    quadratic = params["quadratic"]
    Hs, V = spin_boson(model = "QSBM" if quadratic else "LSBM",
                       epsilon = epsilon, Delta = Delta)
    alp0 = lambd * params["theta_B"] ** 2
    alp1 = -(2.0 * lambd * wB) ** 0.5 * params["theta_B"] ** 2
    alp2 = 0.5 * wB * (params["theta_B"] ** 2 - 1.0)
    poly = parse_coeffs([alp2, alp1, alp0],
                        linear = params["linear"], quadratic = quadratic)
    return dict(beta = beta, wC = wC, Delta = Delta, epsilon = epsilon,
                lambd = lambd, wB = wB, anharmon = anharmon,
                quadratic = quadratic, rescale = rescale, Hs = Hs, V = V,
                poly = poly)
