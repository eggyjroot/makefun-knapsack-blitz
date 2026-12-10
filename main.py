import gc
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from swar import swar_cap


def solve_case(ws, vs, W):
    if not ws:
        return 0
    sumw = sum(ws)
    if sumw <= W:
        return sum(vs)
    if len(ws) >= 24:
        from big import solve_big
        return solve_big(ws, vs, W, sumw)
    sumv = sum(vs)
    if sumv == 0:
        return 0
    if W > 1024:
        from mitm import solve_small_wide
        return solve_small_wide(ws, vs, W, sumv, sumw)
    if max(ws) > W:
        sel = [(w, v) for w, v in zip(ws, vs) if w <= W]
        if not sel:
            return 0
        ws = [w for w, v in sel]
        vs = [v for w, v in sel]
        sumw = sum(ws)
        if sumw <= W:
            return sum(vs)
        sumv = sum(vs)
    if sumv * 4 < W:
        from swarval import swar_val
        return swar_val(ws, vs, W, sumv, sumw)
    return swar_cap(ws, vs, W, sumv)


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


if __name__ == "__main__":
    main()
