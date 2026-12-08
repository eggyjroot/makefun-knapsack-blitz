"""0/1 Knapsack Blitz exact hybrid solver (v8 compile split).

Small cases are solved here with SWAR packed DP; larger cases delegate
to big.py, which imports the core module lazily per case
class so each test process only compiles the code it actually runs.
"""
import gc
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from swar import swar_cap


def solve_case(ws, vs, W):
    if not ws:
        return 0
    sumw0 = sum(ws)
    if sumw0 <= W:
        return sum(vs)
    n0 = len(ws)
    if n0 >= 24:
        from big import solve_big
        return solve_big(ws, vs, W, sumw0)
    if max(ws) > W or min(ws) == 0 or min(vs) == 0:
        base = 0
        fws = []
        fvs = []
        fwa = fws.append
        fva = fvs.append
        for w, v in zip(ws, vs):
            if v > 0 and w <= W:
                if w == 0:
                    base += v
                else:
                    fwa(w)
                    fva(v)
        if not fws:
            return base
        ws, vs = fws, fvs
        sumw0 = sum(ws)
        if sumw0 <= W:
            return base + sum(vs)
        n0 = len(ws)
    else:
        base = 0
    sumv = sum(vs)
    if W <= 1024:
        if sumv * 4 < W:
            from swarval import swar_val
            return base + swar_val(ws, vs, W, sumv, sumw0)
        return base + swar_cap(ws, vs, W, sumv)
    from mitm import solve_small_wide
    return base + solve_small_wide(ws, vs, W, sumv, sumw0)


def main():
    gc.disable()
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    outp = None
    try:
        files = os.listdir(indir)
    except OSError:
        files = []
    if files:
        name = next((f for f in files if f.endswith(".in")), files[0])
        with open(os.path.join(indir, name), "rb") as f:
            data = f.read()
        os.makedirs(outdir, exist_ok=True)
        outp = os.path.join(outdir, name.rsplit(".", 1)[0] + ".out")
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    res = []
    if nums:
        idx = 1
        for _ in range(nums[0]):
            N = nums[idx]
            W = nums[idx + 1]
            idx += 2
            end = idx + 2 * N
            if N >= 1024:
                seg = nums[idx:end]
                res.append(str(solve_case(seg[0::2], seg[1::2], W)))
            else:
                res.append(str(solve_case(nums[idx:end:2], nums[idx + 1:end:2], W)))
            idx = end
    out = "\n".join(res) + "\n" if res else ""
    if outp:
        with open(outp, "w") as f:
            f.write(out)
    else:
        sys.stdout.write(out)


_LAZY = {
    "mitm": "mitm", "_frontier": "mitm", "_estf": "mitm",
    "_fix_core": "core", "_solve_core": "core",
    "_density_sorted": "core", "_lp_ub_sorted": "core",
    "_u2_bound": "core",
    "_bundles": "bundles", "_reduce": "reduce",
    "solve_big": "big",
    "_cap_cache": "swar", "_val_cache": "swarval",
    "swar_val": "swarval",
}


def __getattr__(name):
    mod_name = _LAZY.get(name)
    if mod_name is None:
        raise AttributeError(name)
    import importlib
    return getattr(importlib.import_module(mod_name), name)


if __name__ == "__main__":
    main()
