"""Search for triorthogonal cyclic codes via the transform (Z-set) characterization,
confirmed authoritatively by is_triorthogonal. Then puncture-sweep for gamma."""
from __future__ import annotations
import sys, random, time
sys.path.insert(0, 'scratchpad')
from cyc_engine import *
from qmsd.triorthogonal import is_triorthogonal, shorten_matrix
from qmsd.mindist import min_dependent_columns


def neg_pairing(cosets, n):
    """Pair each coset with its negation. Returns (pairs, self_paired).
    pairs: list of (C, negC) with C != negC (each unordered pair once).
    self_paired: cosets with C == -C (must be in T)."""
    cset = {c: i for i, c in enumerate(cosets)}
    negmap = {}
    for c in cosets:
        nc = tuple(sorted((-x) % n for x in c))
        negmap[c] = nc
    self_paired = []
    pairs = []
    done = set()
    for c in cosets:
        if c in done:
            continue
        nc = negmap[c]
        if nc == c:
            self_paired.append(c)
            done.add(c)
        else:
            pairs.append((c, nc))
            done.add(c); done.add(nc)
    return pairs, self_paired


def build_Z_choice(pairs, choice):
    """choice[i] in {0,1}: put pairs[i][choice] into Z (the other coset into T)."""
    Z = set()
    for (c, nc), ch in zip(pairs, choice):
        Z.update(c if ch == 0 else nc)
    return Z


def maximal_triple_free_greedy(pairs, n, rng, restarts=200):
    """Randomized: choose one coset per pair to maximize |Z| subject to pair_ok (auto)
    and triple_ok. Greedy add cosets (from candidate reps) that don't create a triple."""
    best = None
    cand_reps = []  # flatten: each pair contributes two candidate cosets (mutually exclusive)
    for (c, nc) in pairs:
        cand_reps.append((c, nc))
    for _ in range(restarts):
        order = list(range(len(pairs)))
        rng.shuffle(order)
        Z = set()
        chosen = {}
        for idx in order:
            c, nc = cand_reps[idx]
            for rep in rng.sample([c, nc], 2):
                # try adding rep; check no triple j+k+l=0 introduced & no negation clash
                ok = True
                # negation clash: rep and -rep both in Z? -rep is the OTHER coset (not chosen) -> safe by construction
                trial = Z | set(rep)
                if pair_ok(trial, n) and triple_ok_incremental(Z, set(rep), n):
                    Z = trial
                    chosen[idx] = rep
                    break
        if best is None or len(Z) > len(best):
            best = Z
    return best


def triple_ok_incremental(Z, new, n):
    """Check adding `new` (a set) to Z keeps no j+k+l=0 (j,k,l in Z∪new)."""
    U = Z | new
    Uset = set(U)
    # only need triples involving at least one element of `new`
    Ul = sorted(U); newl = sorted(new)
    for a in newl:
        for b in Ul:
            if (-(a + b)) % n in Uset:
                return False
    return True


def gamma(n_code, k_code, d):
    import math
    return math.log(n_code / k_code) / math.log(d)


if __name__ == '__main__':
    for n, p in [(120, 11), (168, 13)]:
        t0 = time.time()
        cos = cyclotomic_cosets(n, p)
        GFq, alpha = alpha_field(n, p)
        pairs, self_paired = neg_pairing(cos, n)
        rng = random.Random(12345)
        print(f'=== p={p} n={n}: #cosets={len(cos)} #neg-pairs={len(pairs)} '
              f'#self-paired={len(self_paired)} (sizes {[len(c) for c in self_paired]}) ===')
        Zbest = maximal_triple_free_greedy(pairs, n, rng, restarts=120)
        T = Zset(Zbest, n)  # T = complement of Z
        print(f'  greedy max triorth Z: |Z|=dim={len(Zbest)}  |T|={len(T)}  '
              f'pair_ok={pair_ok(Zbest,n)} triple_ok={triple_ok(Zbest,n)}')
        G = generator_matrix(sorted(T), n, p, GFq, alpha)
        print(f'  G shape={G.shape} cyclic={is_cyclic_rowspan(G,p)} '
              f'is_triorthogonal={is_triorthogonal(G,p)}  ({time.time()-t0:.1f}s)')
