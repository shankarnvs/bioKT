"""Independent check of the C-alpha elastic-network spectra (same Hessian as biokt.dynamics.ElasticNetwork).

Reports, per PDB: residues, contacts, connected components of the contact graph, number of
eigenvalues below the BioKt zero threshold (max * 1e-10), slowest nonzero eigenvalue from numpy,
largest eigenvalue, and the residual norm ||H v - lambda v|| for the slowest nonzero mode.
"""
import sys
from pathlib import Path
import numpy as np

CUTOFF = 15.0


def read_ca(path):
    coords = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[16] in " A":
            coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return np.array(coords)


def hessian(x, cutoff=CUTOFF):
    n = len(x)
    h = np.zeros((3 * n, 3 * n))
    adj = [[] for _ in range(n)]
    contacts = 0
    for i in range(n):
        for j in range(i + 1, n):
            d = x[j] - x[i]
            r = np.linalg.norm(d)
            if r > cutoff:
                continue
            contacts += 1
            adj[i].append(j)
            adj[j].append(i)
            u = d / r
            k = np.outer(u, u)
            h[3*i:3*i+3, 3*i:3*i+3] += k
            h[3*j:3*j+3, 3*j:3*j+3] += k
            h[3*i:3*i+3, 3*j:3*j+3] -= k
            h[3*j:3*j+3, 3*i:3*i+3] -= k
    return h, contacts, adj


def components(adj):
    seen = [False] * len(adj)
    count = 0
    for s in range(len(adj)):
        if seen[s]:
            continue
        count += 1
        stack = [s]
        seen[s] = True
        while stack:
            v = stack.pop()
            for w in adj[v]:
                if not seen[w]:
                    seen[w] = True
                    stack.append(w)
    return count


def main(paths):
    print("file\tresidues\tcontacts\tcomponents\tzero_below_threshold\tnumpy_slowest_nonzero\tlargest\tresidual_slowest")
    for p in paths:
        x = read_ca(p)
        h, contacts, adj = hessian(x)
        vals, vecs = np.linalg.eigh(h)
        threshold = vals.max() * 1e-10
        zero = int(np.sum(vals <= threshold))
        nonzero = np.where(vals > threshold)[0]
        slowest = nonzero[0]
        v = vecs[:, slowest]
        resid = np.linalg.norm(h @ v - vals[slowest] * v)
        print(f"{Path(p).stem}\t{len(x)}\t{contacts}\t{components(adj)}\t{zero}\t"
              f"{vals[slowest]:.6g}\t{vals.max():.6g}\t{resid:.3g}")


if __name__ == "__main__":
    main(sys.argv[1:])
