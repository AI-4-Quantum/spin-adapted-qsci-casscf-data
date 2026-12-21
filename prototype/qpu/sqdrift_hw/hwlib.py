"""SqDRIFT circuits of the Fig. 3 bases for IBM hardware (project .venv): drawing, exact circuit simplification,
transpilation onto a fixed 20-qubit region of a backend snapshot, ESP and duration, ideal simulation and sampling
with a per-circuit noise stand-in, and the CSF-SQD energy.

Exact simplification (simplify): the drawn operator sequence is not changed, only gates that do not change the
measured distribution are removed or reduced, using which modes are still definitely occupied or empty:
  * a drawn group none of whose terms can act on the current state (a required mode definitely empty or occupied)
    acts as the identity and is dropped;
  * number-operator (diagonal) groups: factors n_m of definite modes are replaced by 0 or 1 (a term with all modes
    definite is a global phase); consecutive diagonal groups commute and are merged into one gate;
  * diagonal gates after the last excitation only add phases before the Z measurement and are dropped.
After a kept excitation group, every mode that one of its terms creates or annihilates (not both) is indefinite.
With a rotated start determinant (canonical ROHF) no mode is definite; only merging and the trailing drop apply.

Noise stand-in (sample_noisy): each shot of circuit c comes from its ideal state with probability ESP_c and is a
uniform random 2n-bit string otherwise (global depolarizing per circuit, the stand-in that reproduced the 37.7 %
valid fraction of the chicago LUCJ runs).
"""

import dataclasses
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ORB = ROOT / "prototype" / "study_a_orbitals"
for p in (ORB, ROOT / "cluster" / "agent_kit" / "studies", HERE.parent):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from omq import sqd  # noqa: E402
from omq.conventions import read_molcas_fcidump  # noqa: E402

SYSTEMS = ["N2_rhf", "Fe2S2_rohf_loc", "Fe2S2_rohf"]
LOC = "11111000000000011111"  # tasks_orb.LOC: alpha on site A (orbitals 0-4), beta on site B (5-9)
RUNS = HERE.parent / "runs"  # LUCJ dry runs (placement, snapshot) of qpu_lucj_test.py
MEASURED_PER_SHOT = 36e-6  # s per shot incl. everything, chicago LUCJ 10^6 shots (36-37 s), 2026-12-06
LUCJ_CIRCUIT_S = 6.7e-6  # duration of that LUCJ circuit from the backend durations (7.7 us per shot minus 1 us rep delay)
PER_JOB_S = 3.0  # s, chicago 1000-shot job (2026-12-06)


# larger active spaces (Sec. III D): FCIDUMP and open-shell determinant (alpha string, beta string), no rotation
EXTRA = {"Fe2S2_22_split": (HERE.parents[1] / "study_c/fe2s2_22_16_rohf/split.FciDmp",
                            "1111100000111111" "0000011111111111")}  # study_c/run_rohf22.sh BS


def system(name):
    """(problem, reference occupation as bool list or None for the RHF default, rotation or None)."""
    if name in EXTRA:
        path, occ = EXTRA[name]
        return read_molcas_fcidump(str(path)), [c == "1" for c in occ], None
    from tasks_orb import F

    prob = read_molcas_fcidump(str(F[name]))
    if name == "N2_rhf":
        return prob, None, None
    ref = [c == "1" for c in LOC]
    rot = np.load(ORB / "fe2s2" / "rohf_to_loc.npy") if name == "Fe2S2_rohf" else None
    return prob, ref, rot


def sampler(name, n_groups, per_k, seed, keep_diagonal=True, filter_trivial=False, k=3):
    prob, ref, rot = system(name)
    s = sqd.SqDRIFTSampler(num_groups=n_groups, num_randomizations=per_k, time=1.0, krylov_powers=k,
                           filter_trivial=filter_trivial, keep_diagonal=keep_diagonal, seed=seed, reference=ref,
                           reference_rotation=rot)
    return prob, s


# ---------------------------------------------------------------- exact simplification
def _terms(op):
    out = []
    for actions, coeff in op.iter_terms():
        cre = {m for c, m in actions if c}
        ann = {m for c, m in actions if not c}
        out.append(dict(actions=actions, coeff=coeff, need_occ=ann, need_empty=cre - ann, flips=cre ^ ann))
    return out


def _possible(t, definite):
    return all(definite.get(m, 1) == 1 for m in t["need_occ"]) and all(definite.get(m, 0) == 0 for m in t["need_empty"])


def _number_product(modes, coeff):
    from qiskit_fermions.operators import FermionOperator

    op = FermionOperator.from_dict({(): coeff})
    for m in modes:
        op = op @ FermionOperator.from_dict({((True, m), (False, m)): 1.0})
    return op


def simplify(fc, stats=None, merge=True):
    """Exactly simplified copy of a drawn fermionic circuit (see the module docstring). merge: combine consecutive
    diagonal gates into one (exact either way; the better choice depends on the circuit)."""
    from qiskit_fermions.circuit import FermionicCircuit
    from qiskit_fermions.circuit.library import Evolution
    from qiskit_fermions.operators import FermionOperator

    data = list(fc._inner.data)
    first = data[0].operation
    nm = len(fc.modes)
    definite = {m: int(x) for m, x in enumerate(first.occupation)} if first.name == "InitializeModes" else {}
    st = dict(groups=0, dropped_identity=0, dropped_phase=0, reduced_diag=0, merged_diag=0, dropped_trailing=0,
              kept_exc=0)
    out, pending, n_pending = [], None, 0  # out: (operation, is_diagonal)

    def flush():
        nonlocal pending, n_pending
        if pending is not None:
            out.append((Evolution(nm, pending.normal_ordered().simplify(atol=1e-14), 1.0), True))
            st["merged_diag"] += max(n_pending - 1, 0)
        pending, n_pending = None, 0

    for ins in data[1:]:
        op = ins.operation
        assert op.name == "Evolution", op.name
        tau = float(op.params[0])
        st["groups"] += 1
        terms = _terms(op.operator)
        poss = [t for t in terms if _possible(t, definite)]
        if not poss:
            st["dropped_identity"] += 1
            continue
        if all(not t["flips"] for t in terms):  # diagonal group: products of number operators
            red = None
            changed = False
            for t in poss:
                rest = sorted(m for m in t["need_occ"] if m not in definite)
                if not rest:
                    changed = True
                    continue  # constant on the state: global phase
                if len(rest) < len(t["need_occ"]):  # definite factors n_m = 1 left out (sign of the drawn order)
                    changed = True
                    part = _number_product(rest, t["coeff"] * tau * _normal_sign(t["actions"]))
                else:  # unchanged term: its own action list
                    part = FermionOperator.from_dict({tuple(t["actions"]): t["coeff"] * tau})
                red = part if red is None else red + part
            if red is None:
                st["dropped_phase"] += 1
                continue
            st["reduced_diag"] += int(changed)
            pending = red if pending is None else pending + red
            n_pending += 1
            if not merge:
                flush()
            continue
        flush()
        out.append((op, False))
        st["kept_exc"] += 1
        for t in terms:
            for m in t["flips"]:
                definite.pop(m, None)
    flush()
    while out and out[-1][1]:  # diagonal gates after the last excitation: phases before the Z measurement
        out.pop()
        st["dropped_trailing"] += 1
    new = FermionicCircuit(nm)
    new.append(first, new.modes)
    for op, _ in out:
        new.append(op, new.modes)
    if stats is not None:
        for key, v in st.items():
            stats[key] = stats.get(key, 0) + v
    return new


def to_qiskit(fc):
    from qiskit_fermions.transpiler.presets import generate_preset_jw_pass_manager

    qc = generate_preset_jw_pass_manager().run(fc)
    qc.measure_all()
    return qc


# ---------------------------------------------------------------- backend region, transpilation, ESP, duration
def region(name):
    """Snapshot, physical qubits of the LUCJ placement (virtual qubit v = JW qubit v -> phys[v]) and the coupling
    map of the snapshot edges among them (virtual indices), from the LUCJ dry run of this system."""
    d = RUNS / f"{name}_ibm_chicago_1000000"
    meta = json.loads((d / "meta_dryrun.json").read_text())
    snap = json.loads((d / "snapshot.json").read_text())
    phys = [int(q) for q in meta["physical_qubits"]]
    idx = {q: v for v, q in enumerate(phys)}
    edges = [(idx[a], idx[b]) for a, b in (e["q"] for e in snap["edges"]) if a in idx and b in idx]
    return snap, phys, edges, meta


def transpile_region(qc, edges, opt=3, seed=1, layout="fixed"):
    from qiskit import transpile
    from qiskit.transpiler import CouplingMap

    cm = CouplingMap(edges)
    cm.make_symmetric()
    kw = dict(initial_layout=list(range(qc.num_qubits))) if layout == "fixed" else {}
    return transpile(qc, coupling_map=cm, basis_gates=["cz", "rz", "sx", "x"], optimization_level=opt,
                     seed_transpiler=seed, **kw)


def esp_and_duration(isa, snap, phys, info):
    """ESP (product of 1 - error over CZ, sx/x and readouts on the region's physical qubits) and the circuit duration
    (ASAP schedule with the backend's median sx/x and CZ durations, measurement included)."""
    q = snap["qubits"]
    err2 = {tuple(sorted(e["q"])): e["error"] for e in snap["edges"]}
    d1 = info["duration_s"]["sx"]["median"]
    d2 = info["duration_s"]["cz"]["median"]
    dm = info["duration_s"]["measure"]["median"]
    t = np.zeros(isa.num_qubits)
    log_esp, n2, depth = 0.0, 0, 0
    for inst in isa.data:
        name = inst.operation.name
        vs = [isa.find_bit(b).index for b in inst.qubits]
        if name in ("barrier", "delay"):
            continue
        if name == "measure":
            p = phys[vs[0]]
            log_esp += np.log1p(-min(q[p]["readout_error"], 0.999))
            t[vs[0]] += dm
        elif len(vs) == 2:
            e = err2[tuple(sorted((phys[vs[0]], phys[vs[1]])))]
            log_esp += np.log1p(-min(e, 0.999))
            n2 += 1
            s0 = max(t[vs[0]], t[vs[1]])
            t[vs[0]] = t[vs[1]] = s0 + d2
        elif name in ("sx", "x"):
            log_esp += np.log1p(-min(q[phys[vs[0]]]["sx_error"] or 0.0, 0.999))
            t[vs[0]] += d1
    depth = isa.depth(lambda i: i.operation.num_qubits == 2)
    return dict(esp=float(np.exp(log_esp)), cz=n2, depth2q=int(depth), duration_s=float(t.max()))


def qpu_seconds(shots_per_circuit, durations, n_jobs, per_circuit_s):
    """QPU-time model: per shot the measured chicago rate for LUCJ, corrected for the longer circuit; plus per job and
    per circuit overheads (per_circuit_s is an assumption; not measured)."""
    durations = np.asarray(durations)
    shots = np.broadcast_to(shots_per_circuit, durations.shape)
    per_shot = MEASURED_PER_SHOT + (durations - LUCJ_CIRCUIT_S)
    return float((shots * per_shot).sum() + n_jobs * PER_JOB_S + len(durations) * per_circuit_s)


# ---------------------------------------------------------------- simulation and sampling
class Simulator:
    """Ideal final state of a (simplified) drawn circuit in the (N_a, N_b) sector: diagonal gates as phases,
    excitation groups with scipy expm_multiply on ffsim's linear operator (as omq's SqDRIFTSampler)."""

    def __init__(self, prob, rotation=None):
        import ffsim

        self.prob, self.n, self.nelec = prob, prob.norb, prob.nelec_ab
        n, (na, nb) = self.n, self.nelec
        sa = np.asarray(ffsim.addresses_to_strings(range(_comb(n, na)), n, na))
        sb = np.asarray(ffsim.addresses_to_strings(range(_comb(n, nb)), n, nb))
        self.occ_a = ((sa[:, None] >> np.arange(n)) & 1).astype(float)
        self.occ_b = ((sb[:, None] >> np.arange(n)) & 1).astype(float)
        self.rotation = rotation
        self._helper = sqd.SqDRIFTSampler(num_groups=1, num_randomizations=1)

    def _diag(self, op):
        n = self.n
        e = np.zeros((self.occ_a.shape[0], self.occ_b.shape[0]))
        for actions, coeff in op.iter_terms():
            modes = sorted({m for c, m in actions})
            assert all(((True, m) in actions and (False, m) in actions) for m in modes), actions
            # normal-ordered product of number operators: sign of a+_p a+_q a_q a_p = n_p n_q (p != q)
            sign = _normal_sign(actions)
            f = np.ones_like(e)
            for m in modes:
                f = f * (self.occ_a[:, m][:, None] if m < n else self.occ_b[:, m - n][None, :])
            e += np.real(coeff) * sign * f
        return e

    def run(self, fc):
        import ffsim
        import scipy.sparse.linalg as sla

        n, nelec = self.n, self.nelec
        vec = None
        for ins in fc._inner.data:
            op = ins.operation
            if op.name == "InitializeModes":
                occ = np.asarray(op.occupation, bool)
                vec = ffsim.slater_determinant(n, (tuple(np.flatnonzero(occ[:n])), tuple(np.flatnonzero(occ[n:]))))
            elif op.name == "PrepareSlaterDeterminant":
                occ, big = np.asarray(op.occupation, bool), np.asarray(op.rotation_unitary)
                vec = ffsim.slater_determinant(n, (tuple(np.flatnonzero(occ[:n])), tuple(np.flatnonzero(occ[n:]))),
                                               orbital_rotation=(big[:n, :n], big[n:, n:]))
            elif op.name == "Evolution":
                tau = float(op.params[0])
                terms = list(op.operator.iter_terms())
                if all(sorted(m for c, m in a if c) == sorted(m for c, m in a if not c) for a, _ in terms):
                    e = self._diag(op.operator)
                    vec = (vec.reshape(e.shape) * np.exp(-1j * tau * e)).reshape(-1)
                else:
                    lin = ffsim.linear_operator(self._helper._to_ffsim(op.operator, n), n, nelec)
                    vec = sla.expm_multiply(-1j * tau * lin, vec, traceA=0.0)
            else:
                raise ValueError(op.name)
        return vec


def _comb(n, k):
    from math import comb

    return comb(n, k)


def _normal_sign(actions):
    """Sign s with (term as written) = s * prod n_m, for a product of creation/annihilation operators in which every
    mode appears once created and once annihilated (count the transpositions that bring it to a+_m a_m pairs)."""
    seq = list(actions)
    sign = 1
    out = []
    while seq:
        c, m = seq[0]
        assert c, actions  # written normal-ordered: creations first
        j = next(i for i, (cc, mm) in enumerate(seq) if not cc and mm == m)
        sign *= (-1) ** (j - 1)  # move a_m next to a+_m across j - 1 operators
        out.append(m)
        seq = seq[1:j] + seq[j + 1:]
    return sign


def ideal_samples(sim, fcs, shots_each, rng):
    """Ideal samples of every circuit: list of (a, b) int arrays of length shots_each."""
    import ffsim

    out = []
    for fc in fcs:
        vec = sim.run(fc)
        a, b = ffsim.sample_state_vector(vec, norb=sim.n, nelec=sim.nelec, shots=int(shots_each), concatenate=False,
                                         bitstring_type=ffsim.BitstringType.INT, seed=rng)
        out.append((np.asarray(a, np.int64), np.asarray(b, np.int64)))
    return out


def noisy(ideal, esp, shots, n, rng_seed, erasure=False):
    """Shots per circuit (int or one per circuit) from the ideal samples (prefix) with probability ESP_c, uniform
    random 2n-bit strings otherwise (esp = 1: ideal samples only). erasure=True: the failed shots are dropped
    instead (they carry no configurations; the opposite limit to the uniform strings, which fill small spaces)."""
    rng = np.random.default_rng(rng_seed)
    shots = np.broadcast_to(np.asarray(shots, int), (len(ideal),))
    esp = np.broadcast_to(np.asarray(esp, float), (len(ideal),))
    A, B = [], []
    for (a, b), p, s in zip(ideal, esp, shots):
        if s == 0:
            continue
        assert s <= len(a), (s, len(a))
        u = rng.random(s) < p
        r = rng.integers(0, 1 << (2 * n), size=s)
        if erasure:
            A.append(a[:s][u])
            B.append(b[:s][u])
            continue
        A.append(np.where(u, a[:s], r & ((1 << n) - 1)))
        B.append(np.where(u, b[:s], r >> n))
    return np.concatenate(A), np.concatenate(B)


def csf_error(prob, guga, a, b, e_ref):
    """CSF subspace of the shots with the right total N (post-selection as the QPU analysis, shot_scan_test.csf_post)."""
    from recover_test import solve

    conf, st = sqd.select_configurations(a, b, prob, recovery="postselect", occupations=None, rng=None)
    conf = np.unique(conf, axis=0).astype(int)
    if len(conf) == 0:
        return dict(err=None, n_csf=0, n_conf=0, valid=0.0)
    e, n_csf, _ = solve(guga, prob, conf)
    return dict(err=e - e_ref, n_csf=n_csf, n_conf=int(len(conf)), valid=float(st.get("n_used", 0)) / len(a))


def reference_energy(prob):
    from scan import guga_energy

    from omq.solvers.neci_guga import NECIGUGASubspaceSolver

    return guga_energy(NECIGUGASubspaceSolver(rdms=False), prob, "full", prob.ms2)


def guga_solver():
    from omq.solvers.neci_guga import NECIGUGASubspaceSolver

    return NECIGUGASubspaceSolver(rdms=True)


def backend_info():
    return json.loads((HERE / "backend_info_ibm_chicago.json").read_text())


__all__ = ["SYSTEMS", "system", "sampler", "simplify", "to_qiskit", "region", "transpile_region", "esp_and_duration",
           "qpu_seconds", "Simulator", "ideal_samples", "noisy", "csf_error", "reference_energy", "guga_solver",
           "backend_info", "dataclasses"]
