"""Local-search lower-bound improvement (1-swap, two passes)."""
from bisect import bisect_right


def improve_lb_prepared(items, W, cap_g, val_g, UB):
    # Build the greedy taken set, then run the 1-swap improvement.
    taken = bytearray(len(items))
    taken_idx = []
    cap = W
    for i, (w, v) in enumerate(items):
        if w <= cap:
            cap -= w
            taken[i] = 1
            taken_idx.append(i)
    return improve_lb(items, W, cap_g, val_g, taken, taken_idx, UB)


def improve_lb(items, W, cap_g, val_g, taken, taken_idx, UB):
    n = len(items)
    cap = cap_g
    val = val_g
    nt = len(taken_idx)
    if nt * (n - nt) > 20000:
        taken_by_v = sorted(taken_idx, key=lambda i: items[i][1])
        vis = [items[i][1] for i in taken_by_v]
        tws = [items[i][0] for i in taken_by_v]
        nv = len(vis)
        for _pass in range(2):
            improved = False
            for j in range(n):
                if taken[j]:
                    continue
                wj, vj = items[j]
                if wj <= cap:
                    cap -= wj
                    val += vj
                    taken[j] = 1
                    p = bisect_right(vis, vj)
                    vis.insert(p, vj)
                    tws.insert(p, wj)
                    taken_by_v.insert(p, j)
                    nv += 1
                    improved = True
                    continue
                need = wj - cap
                best_i = -1
                best_t = -1
                for t in range(nv):
                    if vis[t] >= vj:
                        break
                    if tws[t] >= need:
                        best_i = taken_by_v[t]
                        best_t = t
                        break
                if best_i >= 0:
                    wi = tws[best_t]
                    vi = vis[best_t]
                    cap += wi - wj
                    val += vj - vi
                    taken[best_i] = 0
                    taken[j] = 1
                    del vis[best_t]
                    del tws[best_t]
                    del taken_by_v[best_t]
                    p = bisect_right(vis, vj)
                    vis.insert(p, vj)
                    tws.insert(p, wj)
                    taken_by_v.insert(p, j)
                    improved = True
            if not improved or val >= UB:
                break
    else:
        for _pass in range(2):
            improved = False
            for j in range(n):
                if taken[j]:
                    continue
                wj, vj = items[j]
                if wj <= cap:
                    cap -= wj
                    val += vj
                    taken[j] = 1
                    taken_idx.append(j)
                    improved = True
                    continue
                need = wj - cap
                best_i = -1
                best_vi = vj
                for i in taken_idx:
                    wi, vi = items[i]
                    if wi >= need and vi < best_vi:
                        best_vi = vi
                        best_i = i
                if best_i >= 0:
                    wi, vi = items[best_i]
                    cap += wi - wj
                    val += vj - vi
                    taken[best_i] = 0
                    taken[j] = 1
                    taken_idx.remove(best_i)
                    taken_idx.append(j)
                    improved = True
            if not improved or val >= UB:
                break
    return val
