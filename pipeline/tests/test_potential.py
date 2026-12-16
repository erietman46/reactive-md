"""The exact potential and its site forces, checked across four independent
implementations: the numpy reference (patchy/potential.py), the JavaScript
core of the HTML generator (reference/patchy_core.js), the Fortran routine
of the generator (reference/patchforce.f) and the Rust engine
(`patchy_md pair`). Plus finite differences of the numpy forces and the
reference values of Tasks 3 and 4."""

import json
import os
import shutil
import subprocess

import numpy as np
import pytest

from patchy import io, potential as P

REF = os.path.join(io.PIPELINE, "reference")
DB = io.load_db()


def params(mid="D4_dW7"):
    p = io.model(DB, mid)["params"]
    return P.Params(eps_b=p["eps_b"], u_h=p["u_h"])


def uf(c, p):
    """Energy and the (4, 3) site forces of one configuration."""
    u, *f = P.site_energy_forces(c[0], c[1], c[2], c[3], p)
    return float(u), np.array(f)


def random_configs(n, seed=1, rmin=0.45, rmax=2.6, aligned=0.7):
    """Pairs at random separations; a fraction with both patches near the
    line of centres (inside or across the switching band)."""
    rng = np.random.default_rng(seed)
    out = []
    for k in range(n):
        r = rng.uniform(rmin, rmax)
        e = rng.normal(size=3)
        e /= np.linalg.norm(e)
        if rng.uniform() < aligned:
            def tilt(axis):
                th = np.radians(rng.uniform(0, 35))
                p = rng.normal(size=3)
                p -= p.dot(axis) * axis
                p /= np.linalg.norm(p)
                return np.cos(th) * axis + np.sin(th) * p
            n1, n2 = tilt(e), tilt(-e)
        else:
            n1 = rng.normal(size=3)
            n1 /= np.linalg.norm(n1)
            n2 = rng.normal(size=3)
            n2 /= np.linalg.norm(n2)
        a1 = rng.uniform(-3, 3, size=3)
        a2 = a1 + r * e
        out.append([a1, a1 + n1, a2, a2 + n2])
    return np.array(out)


def test_finite_differences_of_the_numpy_site_forces():
    p = params()
    cf = random_configs(300, seed=3)
    h = 1e-6
    for c in cf:
        u, f = uf(c, p)
        for s in range(4):
            for k in range(3):
                cp, cm = c.copy(), c.copy()
                cp[s, k] += h
                cm[s, k] -= h
                fd = -(P.site_energy(*cp, p) - P.site_energy(*cm, p)) / (2 * h)
                assert abs(fd - f[s, k]) <= 2e-5 * (1 + abs(f[s, k])), (c, s, k, fd, f[s, k])
        assert np.allclose(f.sum(0), 0, atol=1e-9 * (1 + np.abs(f).max()))


def test_task3_and_task4_reference_values():
    p = params("D3_dW7")
    assert P.U0(0.6, p) == pytest.approx(1752.1, rel=2e-3)
    assert P.Ub(0.5, p) == pytest.approx(27.2, rel=5e-3)
    assert p.alpha1 == pytest.approx(12.62, abs=0.01)
    assert p.alpha2 == pytest.approx(4.75, abs=0.01)
    # facing pair at the bond minimum: U = Ub(r_b) = -eps_b
    a1 = np.zeros(3)
    u, _ = uf(np.array([a1, a1 + [1, 0, 0], a1 + [0.6, 0, 0], a1 + [-0.4, 0, 0]]), p)
    assert u == pytest.approx(-p.eps_b, rel=1e-12)


@pytest.mark.skipif(shutil.which("node") is None, reason="node not installed")
def test_against_the_javascript_core_of_the_generator():
    p = params("D3_dW7")
    r = np.linspace(0.45, 2.6, 431)
    js = f"""
const PL = require({json.dumps(os.path.join(REF, 'patchy_core.js'))});
const r = {json.dumps(r.tolist())};
console.log(JSON.stringify({{u0: r.map(PL.U0), ub: r.map(x => PL.Ub(x, {p.eps_b!r}, {p.u_h!r})),
  al: PL.alphas({p.eps_b!r}, {p.u_h!r})}}));
"""
    out = json.loads(subprocess.check_output(["node", "-e", js], text=True))
    assert np.allclose(out["u0"], P.U0(r, p), rtol=1e-12, atol=1e-12)
    assert np.allclose(out["ub"], P.Ub(r, p), rtol=1e-12, atol=1e-12)
    assert np.allclose(out["al"], [p.alpha1, p.alpha2], rtol=1e-12)


FORTRAN_DRIVER = """
      Program Drive
      Implicit None
      Double Precision R1a(3),R1b(3),R2a(3),R2b(3),U
      Double Precision F1a(3),F1b(3),F2a(3),F2b(3)
      Integer N,I
      Read(*,*) N
      Do I=1,N
         Read(*,*) R1a,R1b,R2a,R2b
         Call Patchforce(R1a,R1b,R2a,R2b,U,F1a,F1b,F2a,F2b)
         Write(*,'(13ES25.16E3)') U,F1a,F1b,F2a,F2b
      Enddo
      End

      Double Precision Function Sstep(X)
      Implicit None
      Double Precision X
      Sstep = 0.0d0
      If (X.Ge.1.0d0) Sstep = 1.0d0
      If (X.Gt.0.0d0 .And. X.Lt.1.0d0)
     &     Sstep = X*X*X*(10.0d0 + X*(-15.0d0 + 6.0d0*X))
      Return
      End
"""


@pytest.mark.skipif(shutil.which("gfortran") is None, reason="gfortran not installed")
def test_against_the_fortran_routine_of_the_generator(tmp_path):
    """patchforce.f as extracted from the generator, with two textual
    changes only: the model parameters (Epsb, Uh) set to the database model
    and Sigb written to full precision (the generator prints 6 digits); the
    generator's listing calls Sstep without defining it, so the driver
    supplies the quintic S of the paper."""
    mid = "D4_dW7"
    m = io.model(DB, mid)["params"]
    p = params(mid)
    src = open(os.path.join(REF, "patchforce.f")).read()
    src = src.replace("Sigb = 0.534539d0", f"Sigb = {p.sigma_b:.17e}".replace("e", "d"))
    src = src.replace("Epsb = 10.244423d0", f"Epsb = {m['eps_b']:.17e}".replace("e", "d"))
    src = src.replace("Uh   = -0.089525d0", f"Uh = {m['u_h']:.17e}".replace("e", "d"))
    src = src.replace("Pi   = 3.14159265358979d0", "Pi = 3.14159265358979324d0")
    assert f"{m['eps_b']:.17e}".replace("e", "d") in src
    (tmp_path / "pf.f").write_text(src + FORTRAN_DRIVER)
    exe = tmp_path / "pf"
    subprocess.check_call(["gfortran", "-O2", "-ffixed-line-length-132", "-o", str(exe), str(tmp_path / "pf.f")])
    cf = random_configs(400, seed=7)
    inp = f"{len(cf)}\n" + "\n".join(" ".join(f"{x:.17e}" for x in c.ravel()) for c in cf) + "\n"
    out = subprocess.run([str(exe)], input=inp, capture_output=True, text=True, check=True).stdout
    vals = np.array([[float(x) for x in line.split()] for line in out.strip().splitlines()])
    for c, v in zip(cf, vals):
        u, f = uf(c, p)
        f = f.ravel()
        assert v[0] == pytest.approx(u, rel=1e-10, abs=1e-10)
        assert np.allclose(v[1:], f, rtol=1e-9, atol=1e-9 * (1 + np.abs(f).max()))


@pytest.mark.skipif(not os.path.exists(io.BINARY), reason="patchy_md not built (cargo build --release)")
def test_against_the_rust_engine(tmp_path):
    for mid in ["D2_dW6.5", "D4_dW9", "D6_dW8"]:
        p = params(mid)
        cf = random_configs(500, seed=11)
        q = tmp_path / "pairs.json"
        q.write_text(json.dumps({"params": io.model_params(io.model(DB, mid)), "configs": cf.tolist()}))
        out = json.loads(subprocess.check_output([io.BINARY, "pair", str(q)], text=True))
        for c, o in zip(cf, out):
            u, f = uf(c, p)
            assert o["u"] == pytest.approx(u, rel=1e-11, abs=1e-11)
            assert np.allclose(np.array(o["f"]), f, rtol=1e-10, atol=1e-10 * (1 + np.abs(f).max()))
