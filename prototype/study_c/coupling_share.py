"""Share of the M_S = 0 determinants of the sampled configurations that the alpha x beta product contains (Sec. III A of the
main text), for the SKQD samples of Fe2S2 CAS(22e,16o) in split-localized ROHF orbitals (same draws as scan_c.py).

Usage: python coupling_share.py KRYLOV_DIR   (states k00.npy ... k15.npy written by krylov_c.py) -> coupling_share.out
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ffsim
from omq import sqd
from omq.conventions import read_molcas_fcidump
from scan_c import rotate_state
R = HERE / "fe2s2_22_16_rohf"
prob = read_molcas_fcidump(str(R / "split.FciDmp")); n, nelec = prob.norb, prob.nelec_ab
U = np.load(R / "U_split.npy")
vecs = [rotate_state(np.load(Path(sys.argv[1]) / f"k{i:02d}.npy"), U, prob) for i in range(16)]
print("states ready", flush=True)
bits = lambda s: (np.asarray(s, dtype=np.int64)[:, None] >> np.arange(n)) & 1
w3 = 3 ** np.arange(n, dtype=np.int64)
for seed in (0, 1, 2):
    rng = np.random.default_rng(seed); per = np.full(16, 1_000_000 // 16); per[: 1_000_000 % 16] += 1
    sa, sb = [], []
    for v, k in zip(vecs, per):
        a, b = ffsim.sample_state_vector(v, norb=n, nelec=nelec, shots=int(k), concatenate=False, bitstring_type=ffsim.BitstringType.INT, seed=rng)
        sa.append(np.asarray(a)); sb.append(np.asarray(b))
    a, b = np.concatenate(sa), np.concatenate(sb); p = rng.permutation(len(a)); a, b = a[p], b[p]
    for k in (1000, 3000, 10000, 30000, 100000):
        confs, _ = sqd.configurations_from_strings(a[:k], b[:k], n)
        clo = sqd.n_determinants_of_configurations(confs, nelec)
        keys = np.unique(np.asarray(confs, dtype=np.int64) @ w3)
        ua, ub = sqd.determinant_sqd_strings(a[:k], b[:k], nelec)
        ka, kb = bits(ua) @ w3, bits(ub) @ w3
        hit = sum(int(np.isin(x + kb, keys).sum()) for x in ka)
        print(seed, k, "conf", len(confs), "closure", clo, "product", len(ua) * len(ub), "inside", hit, "share %.2f%%" % (100 * hit / clo), flush=True)
