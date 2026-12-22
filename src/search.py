#!/usr/bin/env python3
"""Coarse-to-fine search, the way the constructions in results/ were found.

    python3 src/search.py 3d               # prisms, n = 8 ... 256
    python3 src/search.py para             # parallelograms, n = 16 ... 128
    python3 src/search.py tri --mirror     # triangles, mirror-symmetric positions only
    python3 src/search.py 3d --scale 0.1   # a quick look, a tenth of the time

Small n are searched from random positions. Then every needle of the best few
constructions is split into two needles of half the width, which does not enlarge
the union, and the result is improved for 2n.

In 3D every size has two steps. First both factors f and g are free. Then each
factor found is paired with its own upside-down copy, and the search goes on with
that form fixed.

Needs gcc; the work is done by kakeya.c. The runs are limited by time, so results
differ from machine to machine and from seed to seed. Constructions are written to
results_local/ as plain lists of positions.
"""
import argparse, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = "results_local"
EXE = os.path.join(OUT, "kakeya")
# n, seconds from random positions (0: none), seconds per restart there, seconds per
# split construction, (3D: seconds per paired construction,) how many go on to 2n
PLAN_2D = {
    "tri": [(16, 15, 2, 0, 8), (32, 60, 8, 8, 14), (64, 0, 0, 30, 10), (128, 0, 0, 100, 4)],
    "para": [(16, 15, 2, 0, 8), (32, 80, 10, 10, 12), (64, 0, 0, 40, 8), (128, 0, 0, 110, 4)],
}
PLAN_3D = [(8, 8, 1, 0, 3, 6), (16, 20, 2, 0, 4, 10), (32, 60, 6, 6, 10, 10), (64, 0, 0, 35, 25, 8), (128, 0, 0, 60, 50, 4), (256, 0, 0, 100, 100, 1)]


def split(x, n):
    return [w for v in x for w in (v + 0.5 / n, v)]


def flip(f):
    """turn a factor upside down: its width at height c becomes the one at 1 - c"""
    n = len(f)
    return [f[n - 1 - k] - k / n for k in range(n)]


def value(kind, x, n):
    r = subprocess.run([EXE, "eval", kind, str(n)], input="\n".join(map(repr, x)), capture_output=True, text=True)
    return float(r.stderr.split()[1])


def distinct(pool, k):
    best = []
    for v, x in sorted(pool, key=lambda r: r[0]):
        if len(best) < k and all(abs(v - u) > 1e-7 for u, _ in best):
            best.append((v, x))
    return best


class Search:
    def __init__(self, a):
        self.a, self.count = a, 0

    def run(self, kind, n, seconds, starts=(), epoch=None):
        """random restarts (no starts) or one run from each start; returns all epoch results"""
        jobs = [(seconds, x) for x in starts] or [(seconds, None)] * self.a.workers
        def one(job):
            sec, x = job
            self.count += 1
            name = os.path.join(OUT, f"{kind}{n}_{self.a.seed}_{self.count}")
            for old in (name, name + ".pool"):
                if os.path.exists(old):
                    os.remove(old)
            cmd = [EXE, "run", kind, str(n), str(sec), str(self.a.seed * 1000 + self.count), name]
            if x is not None:
                open(name + ".start", "w").write("\n".join(map(repr, x)))
                cmd.append(name + ".start")
            env = dict(os.environ, EPOCH=str(sec if x is not None else epoch * self.a.scale),
                       PRAND="0" if x is not None else "0.8", MIRROR=str(int(self.a.mirror)))
            subprocess.run(cmd, env=env, stdout=subprocess.DEVNULL, check=True)
            rows = [[float(v) for v in line.split()] for line in open(name + ".pool")]
            return [(r[0], r[1:]) for r in rows]
        with ThreadPoolExecutor(self.a.workers) as ex:
            return [r for pool in ex.map(one, jobs) for r in pool]

    def report(self, name, n, best, t0):
        path = os.path.join(OUT, f"{name}_n{n}_seed{self.a.seed}.txt")
        open(path, "w").write("\n".join(map(repr, best[1])) + "\n")
        print(f"{name} n = {n}: {best[0]:.10f} after {time.time() - t0:.0f} s -> {path}", flush=True)

    def flat(self, kind):
        best, s = [], self.a.scale
        for n, multi, epoch, each, keep in PLAN_2D[kind]:
            if n > self.a.max_n:
                break
            t0, pool = time.time(), []
            if multi:
                pool += self.run(kind, n, multi * s, epoch=epoch)
            if each:
                pool += self.run(kind, n, each * s, [split(x, n // 2) for _, x in best])
            best = distinct(pool, keep)
            self.report(kind, n, best[0], t0)

    def solid(self):
        best, s = [], self.a.scale                       # best: list of (volume, f), second factor = flip(f)
        for n, multi, epoch, free, paired, keep in PLAN_3D:
            if n > self.a.max_n:
                break
            t0, pool = time.time(), []
            if multi:
                pool += self.run("prism", n, multi * s, epoch=epoch)
            if free and best:
                h = n // 2
                pool += self.run("prism", n, free * s, [split(f, h) + split(flip(f), h) for _, f in best])
            factors = [f for _, z in pool for f in (z[:n], flip(z[n:]))]
            start = distinct([(value("sym", f, n), f) for f in factors], keep)
            best = distinct(start + self.run("sym", n, paired * s, [f for _, f in start]), keep)
            v, f = best[0]
            self.report("3d", n, (v, f + flip(f)), t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["3d", "tri", "para"])
    ap.add_argument("--mirror", action="store_true")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--scale", type=float, default=1.0, help="multiply all times")
    ap.add_argument("--max-n", type=int, default=256)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-fno-finite-math-only", "-o", EXE,
                    os.path.join(HERE, "kakeya.c"), "-lm"], check=True)
    search = Search(a)
    search.solid() if a.kind == "3d" else search.flat(a.kind)


if __name__ == "__main__":
    main()
