# Exact Cover Blitz (R <= 64, C <= 30) — 65-Bit SWAR Lane Solver (v4).
import os

_TBIT = {str(c).encode(): 1 << (65 * c + 64) for c in range(30)}


def _ensure(r):
    cf = 0
    col_map = _col_map
    for tok in _row_toks[r]:
        cf |= col_map[tok]
    _compat[r] = ck = (_all_av ^ cf) * _l_one
    return ck


def _find(at0, M, mm1):
    global _bt
    at = at0
    forced = 0
    while True:
        M1 = M & mm1
        M1_m1 = M1 + _l_sub
        xc = M1_m1 & at
        if xc == at:
            break
        rb = (M >> ((at ^ xc).bit_length() - 65)) & 0xFFFFFFFFFFFFFFFF
        r = rb.bit_length()
        forced |= rb
        at ^= _row_top[r]
        if not at:
            return -forced
        M &= _compat[r] or _ensure(r)
        mm1 = M + _l_sub
        if (mm1 & at) != at:
            return 0
    if _dead and at in _dead:
        return 0
    while True:
        M1 &= M1_m1
        M1_m1 = M1 + _l_sub
        xc = M1_m1 & at
        if xc != at:
            cands = (M >> ((at ^ xc).bit_length() - 65)) & 0xFFFFFFFFFFFFFFFF
            break
    while cands:
        rb = cands & -cands
        cands ^= rb
        r = rb.bit_length()
        nat = at ^ _row_top[r]
        if not nat:
            return forced | rb
        if _dead and nat in _dead:
            continue
        nM = M & (_compat[r] or _ensure(r))
        nMm = nM + _l_sub
        if (nMm & nat) == nat and (sub := _find(nat, nM, nMm)):
            return forced | rb | abs(sub)
    _bt += 1
    if _bt > 40:
        _dead.add(at)
        _dead.add(at0)
    return 0


def _solve(R, C, lines, start):
    global _l_one, _l_sub, _all_av, _row_top, _row_toks, _col_map, _compat, _dead, _bt
    tbit = _TBIT
    _l_one = l_one = ((1 << 65 * C) - 1) // 0x1FFFFFFFFFFFFFFFF
    l_top = l_one << 64
    dedup = {}
    raw = []
    for ln in lines[start : start + R]:
        toks = ln.split()
        mask = 0
        for tok in toks:
            mask |= tbit[tok]
        raw.append(mask)
        dedup[mask] = toks
    if raw[0] == l_top:
        return "0"
    _row_top = row_top = [0, *dedup]
    n = len(row_top) - 1
    if n == 1:
        return "-1"

    cp = 0
    for m in reversed(row_top):
        cp = (cp << 1) | m
    M = cp = cp >> 65

    _col_map = col_map = {}
    for tok in tbit:
        col_map[tok] = cp & 0xFFFFFFFFFFFFFFFF
        cp >>= 65
        if not cp:
            break

    _l_sub = l_sub = l_top - l_one
    _all_av = av = (1 << n) - 1
    _compat = compat = [0] * (n + 1)
    _row_toks = [None, *dedup.values()]
    _dead = set()
    _bt = 0

    at = l_top
    ans = wit = tries = 0

    while at:
        mm1 = M + l_sub
        if (mm1 & at) != at:
            return "-1"
        xc = ((M & mm1) + l_sub) & at
        if xc != at:
            frb = (M >> ((at ^ xc).bit_length() - 65)) & 0xFFFFFFFFFFFFFFFF
        elif wit or tries > 2 or _bt > 9:
            if not wit:
                wit = _find(at, M, mm1)
                if not wit:
                    return "-1"
                if wit < 0:
                    ans |= -wit
                    break
            w_bit = wit & -wit
            cands = av & (w_bit - 1)
            frb = 0 if cands else w_bit
            rb = cands & -cands
        else:
            tries += 1
            rb = av & -av
            frb = 0

        if frb:
            fr = frb.bit_length()
            ans |= frb
            wit &= ~frb
            at ^= row_top[fr]
            if not at:
                break
            c = compat[fr] or _ensure(fr)
            av &= c
            M &= c
            continue

        av ^= rb
        r = rb.bit_length()
        rm = row_top[r]
        nat = at ^ rm
        if not nat:
            ans |= rb
            break
        M ^= rm >> (65 - r)
        c = compat[r] or _ensure(r)
        nM = M & c
        nMm = nM + l_sub
        if (nMm & nat) == nat and (sub := _find(nat, nM, nMm)):
            ans |= rb
            if sub < 0:
                ans |= -sub
                break
            at, av, M, wit = nat, av & c, nM, sub

    out = []
    while ans:
        rb = ans & -ans
        ans ^= rb
        r = rb.bit_length()
        out.append(str(r - 1 if n == R else raw.index(row_top[r])))
    return " ".join(out)


if __name__ == "__main__":
    g = os.environ.get
    in_d = g("MAKEFUN_INPUT_DIR", "/input") + "/"
    out_d = g("MAKEFUN_OUTPUT_DIR", "/output") + "/"
    for fn in os.listdir(in_d):
        if fn.endswith(".in"):
            break
    ob = getattr(os, "O_BINARY", 0)
    rfd = os.open(in_d + fn, os.O_RDONLY | ob)
    lines = os.read(rfd, os.fstat(rfd).st_size).splitlines()
    idx = 1
    out = []
    for _ in range(int(lines[0])):
        R, C = map(int, lines[idx].split())
        out.append(_solve(R, C, lines, idx + 1))
        idx += R + 1
    fd = os.open(out_d + fn[:-3] + ".out", os.O_WRONLY | os.O_CREAT | os.O_TRUNC | ob)
    os.write(fd, ("\n".join(out) + "\n").encode())
    os.close(fd)
    os._exit(0)
