"""Unit tests of the engine-independent part of the PLUMED-REX patch (run with `pytest -q tests/unit`).

1. Compiles tests/unit/test_rex_core.f90 with gfortran. That program includes src/plumed_rex_core.inc.f90, the same
   file that is compiled into Tinker-HP, and runs six tests (random numbers, pairing, Metropolis criterion, and a
   replica-exchange Monte Carlo run on harmonic oscillators with a known answer).
2. Checks the first 20 random numbers of the Fortran generator against an independent implementation of MRG32k3a
   written here with exact Python integers (recurrence and constants of L'Ecuyer, Oper. Res. 47, 159 (1999))."""
import pathlib, shutil, subprocess, pytest

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE.parent.parent / "src"


def mrg32k3a(seed, count):
    """MRG32k3a with exact integer arithmetic; all six state components start at `seed`."""
    m1, m2 = 4294967087, 4294944443
    s1, s2, out = [seed] * 3, [seed] * 3, []
    for _ in range(count):
        p1 = (1403580 * s1[1] - 810728 * s1[0]) % m1
        s1 = [s1[1], s1[2], p1]
        p2 = (527612 * s2[2] - 1370589 * s2[0]) % m2
        s2 = [s2[1], s2[2], p2]
        out.append(((p1 - p2) % m1 or m1) / (m1 + 1))
    return out


@pytest.fixture(scope="module")
def output(tmp_path_factory):
    if shutil.which("gfortran") is None:
        pytest.skip("gfortran not found")
    exe = tmp_path_factory.mktemp("build") / "test_rex_core"
    subprocess.run(["gfortran", "-O2", "-cpp", "-ffree-line-length-none", f"-I{SRC}", f"-J{exe.parent}",
                    str(HERE / "test_rex_core.f90"), "-o", str(exe)], check=True)
    run = subprocess.run([str(exe)], capture_output=True, text=True)
    (HERE / "unit_test_output.txt").write_text(run.stdout)
    return run


def test_fortran_suite_passes(output):
    assert output.returncode == 0, output.stdout
    lines = [l for l in output.stdout.splitlines() if l.startswith(("PASS", "FAIL"))]
    assert len(lines) == 6 and all(l.startswith("PASS") for l in lines), output.stdout


def test_rng_matches_exact_integer_reference(output):
    got = [float(l.split()[2]) for l in output.stdout.splitlines() if l.startswith("RNG")]
    ref = mrg32k3a(12345, 20)
    assert len(got) == 20
    assert max(abs(a - b) for a, b in zip(got, ref)) < 1e-15


def test_python_reference_is_uniform():
    u = mrg32k3a(2026, 200000)
    mean = sum(u) / len(u)
    assert abs(mean - 0.5) < 0.004 and 0.0 < min(u) and max(u) < 1.0
