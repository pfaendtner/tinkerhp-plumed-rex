"""Readers shared by the analysis scripts. Only numpy is needed.

Units: Tinker-HP and the exchange log use kcal/mol and Angstrom; PLUMED files (COLVAR) use kJ/mol and nm."""
import glob, gzip, math, os, re
import numpy as np

KCAL = 4.184                      # kJ per kcal
GASCONST = 1.98720415e-3          # kcal/mol/K, the value in Tinker-HP (units module)
CONVERT = 418.4                   # kcal/mol -> g A^2/ps^2, Tinker-HP "convert"
CENTRES = [0.26, 0.30, 0.34, 0.38, 0.42, 0.46, 0.50, 0.54]   # nm, tests/engine/engine_tests.sh
KAPPA = 2000.0                    # kJ/mol/nm^2
BOX = 18.643                      # A, watersmall
TEMP = 298.0


def xopen(path):
    """Open a text file that may have been stored gzip-compressed (<path>.gz) in results/raw."""
    if not os.path.exists(path) and os.path.exists(path + ".gz"):
        return gzip.open(path + ".gz", "rt", errors="replace")
    return open(path, errors="replace")


def have(path):
    return os.path.exists(path) or os.path.exists(path + ".gz")


def mrg32k3a(seed, count):
    """Exact-integer MRG32k3a (L'Ecuyer 1999); independent of the Fortran in src/plumed_rex_core.inc.f90."""
    m1, m2 = 4294967087, 4294944443
    s1, s2, out = [seed] * 3, [seed] * 3, []
    for _ in range(count):
        p1 = (1403580 * s1[1] - 810728 * s1[0]) % m1
        s1 = [s1[1], s1[2], p1]
        p2 = (527612 * s2[2] - 1370589 * s2[0]) % m2
        s2 = [s2[1], s2[2], p2]
        out.append(((p1 - p2) % m1 or m1) / (m1 + 1))
    return out


def read_rexlog(path):
    """Return (E, S, header) from one <name>_repsNNN_rex.log. E rows: attempt step plumed_step lo hi dlo dhi delta u acc.
    S rows: attempt step plumed_step replica partner bias_old bias_pred bias_new dfmax."""
    E, S, head = [], [], []
    for l in xopen(path):
        t = l.split()
        if not t:
            continue
        if t[0] == "E":
            E.append([float(x) for x in t[1:]])
        elif t[0] == "S":
            S.append([float(x) for x in t[1:]])
        elif t[0].startswith("#"):
            head.append(l.rstrip())
    return np.array(E), np.array(S).reshape(-1, 9), head


def read_colvar(path):
    """PLUMED COLVAR -> array (rows of floats), comment lines skipped."""
    rows = [l.split() for l in xopen(path) if l.strip() and not l.startswith("#")]
    n = max(len(r) for r in rows)                      # a run that was killed can leave a truncated last line
    out = []
    for r in rows:
        if len(r) == n:
            try:
                out.append([float(x) for x in r])
            except ValueError:
                pass
    return np.array(out)


def colvar_steps(c):
    """PLUMED step of every COLVAR row, from the time column (uniform spacing)."""
    dt = np.median(np.diff(c[:, 0]))
    return np.rint(c[:, 0] / dt).astype(int) * 1, dt


def averages(path):
    """Block averages printed by Tinker-HP dynamic ("Average Values for the Last N Out of M Dynamics Steps").
    Returns dict of arrays: step, etot, epot, ekin, temp (kcal/mol, K)."""
    out = {"step": [], "etot": [], "epot": [], "ekin": [], "temp": []}
    cur = None
    for l in xopen(path):
        m = re.search(r"Average Values for the Last\s+(\d+)\s+Out of\s+(\d+)", l)
        if m:
            cur = int(m.group(2)); continue
        if cur is None:
            continue
        for k, lab in (("etot", "Total Energy"), ("epot", "Potential Energy"), ("ekin", "Kinetic Energy"), ("temp", "Temperature")):
            if l.strip().startswith(lab):
                out[k].append(float(l.split()[2 if k != "temp" else 1]))
                if k == "temp":
                    out["step"].append(cur); cur = None
    n = min(len(v) for v in out.values())
    return {k: np.array(v[:n]) for k, v in out.items()}


def step_energies(path):
    """Per-step lines of a verbose Tinker-HP dynamic log: 'step E_total E_potential E_kinetic T'. Returns array (n, 5)."""
    rows = []
    for l in xopen(path):
        t = l.split()
        if len(t) == 5 and t[0].isdigit():
            try:
                rows.append([float(x) for x in t])
            except ValueError:
                pass
    return np.array(rows)


def bias_kcal(d_nm, centre_nm, kappa=KAPPA):
    return 0.5 * kappa * (d_nm - centre_nm) ** 2 / KCAL


def block_sem(x, nblock=5):
    b = np.array([np.mean(s) for s in np.array_split(np.asarray(x), nblock)])
    return b.std(ddof=1) / math.sqrt(nblock)


def reps(pattern):
    """Sorted list of files matching a pattern that contains the replica index."""
    return sorted(glob.glob(pattern))
