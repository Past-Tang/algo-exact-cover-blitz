# Exact Cover Blitz (R <= 64, C <= 30) — Unified 65-Bit SWAR Lane Solver (v3).
# Direct 65-bit lane masks, zero-copy shift-OR packing, 5-step SWAR conflict folding,
# 1-based bit_length indexing, delayed dead-state cache, unique-prop shortcut & os._exit(0).
import os

_TBIT = {str(c).encode(): 1 << (65 * c + 64) for c in range(30)}
_LONE = [0]
for _c in range(30):
    _LONE.append(_LONE[-1] | (1 << (65 * _c)))


def _solve(R, C, lines, start):
    bg = _TBIT.__getitem__
    l_one = _LONE[C]
    l_top = l_one << 64
    m0 = sum(map(bg, lines[start].split()))
    if m0 == l_top:
        return "0"
    if R == 1:
        return "-1"

    raw_top = [m0] + [sum(map(bg, ln.split())) for ln in lines[start + 1 : start + R]]
    row_top = [0, *dict.fromkeys(raw_top)]
    n = len(row_top) - 1
    if n == 1:
        return "-1"

    col_pack = 0
    for m in reversed(row_top):
        col_pack = (col_pack << 1) | m
    col_pack >>= 65

    m64 = 0xFFFFFFFFFFFFFFFF
    l_sub = l_top - l_one
    all_av = (1 << n) - 1
    compat = [0] * (n + 1)

    def ensure(r):
        rt = row_top[r]
        x = col_pack & (rt - (rt >> 64))
        x |= x >> 1040
        x |= x >> 520
        x |= x >> 260
        x |= x >> 130
        x |= x >> 65
        ck = (all_av ^ (x & m64)) * l_one
        compat[r] = ck
        return ck

    dead = set()
    bt = 0

    def find_one(at0, M_c, M_m1):
        nonlocal bt
        at_c = at0
        forced = 0
        while True:
            M1 = M_c & M_m1
            M1_m1 = M1 + l_sub
            xc = M1_m1 & at_c
            if xc == at_c:
                break
            rb = (M_c >> ((at_c ^ xc).bit_length() - 65)) & m64
            r = rb.bit_length()
            forced |= rb
            at_c ^= row_top[r]
            if not at_c:
                return -forced
            M_c &= compat[r] or ensure(r)
            M_m1 = M_c + l_sub
            if (M_m1 & at_c) != at_c:
                return 0

        if dead and at_c != at0 and at_c in dead:
            return 0

        while True:
            M1 &= M1_m1
            M1_m1 = M1 + l_sub
            xc = M1_m1 & at_c
            if xc != at_c:
                cands = (M_c >> ((at_c ^ xc).bit_length() - 65)) & m64
                break

        while cands:
            rb = cands & -cands
            cands ^= rb
            r = rb.bit_length()
            nat = at_c ^ row_top[r]
            if not nat:
                return forced | rb
            if dead and nat in dead:
                continue
            nM = M_c & (compat[r] or ensure(r))
            nM_m1 = nM + l_sub
            if (nM_m1 & nat) != nat:
                continue
            sub = find_one(nat, nM, nM_m1)
            if sub:
                return forced | rb | (-sub if sub < 0 else sub)

        bt += 1
        if bt > 40:
            dead.add(at_c)
            dead.add(at0)
        return 0

    atop = l_top
    av = all_av
    M = col_pack
    ans = wit = tries = 0

    while atop:
        while True:
            mm1 = M + l_sub
            if not wit and (mm1 & atop) != atop:
                return "-1"
            xc = ((M & mm1) + l_sub) & atop
            if xc != atop:
                frb = (M >> ((atop ^ xc).bit_length() - 65)) & m64
            elif wit:
                w_bit = wit & -wit
                cands = av & (w_bit - 1)
                if cands:
                    rb = cands & -cands
                    break
                frb = w_bit
            elif tries < 3 and bt < 10:
                tries += 1
                rb = av & -av
                break
            else:
                wit = find_one(atop, M, mm1)
                if not wit:
                    return "-1"
                if wit < 0:
                    ans |= -wit
                    atop = 0
                    break
                continue
            fr = frb.bit_length()
            ans |= frb
            wit ^= wit & frb
            atop ^= row_top[fr]
            if not atop:
                break
            cp = compat[fr] or ensure(fr)
            av &= cp
            M &= cp
        if not atop:
            break

        av ^= rb
        r = rb.bit_length()
        rt = row_top[r]
        nat = atop ^ rt
        if not nat:
            ans |= rb
            break
        M ^= rt >> (65 - r)
        if not (dead and nat in dead):
            cp = compat[r] or ensure(r)
            nM = M & cp
            nM_m1 = nM + l_sub
            if (nM_m1 & nat) == nat:
                sub = find_one(nat, nM, nM_m1)
                if sub:
                    ans |= rb
                    if sub < 0:
                        ans |= -sub
                        break
                    atop, av, M, wit = nat, av & cp, nM, sub

    out = []
    while ans:
        rb = ans & -ans
        ans ^= rb
        r = rb.bit_length()
        out.append(str(r - 1 if n == R else raw_top.index(row_top[r])))
    return " ".join(out)


if __name__ == "__main__":
    g = os.environ.get
    in_d = g("MAKEFUN_INPUT_DIR", "/input")
    out_d = g("MAKEFUN_OUTPUT_DIR", "/output")
    for fn in os.listdir(in_d):
        if fn.endswith(".in"):
            break
    with open(in_d + "/" + fn, "rb") as f:
        lines = f.read().splitlines()
    idx = 1
    out = []
    for _ in range(int(lines[0])):
        R, C = map(int, lines[idx].split())
        idx += 1
        out.append(_solve(R, C, lines, idx))
        idx += R
    with open(out_d + "/" + fn[:-3] + ".out", "wb") as f:
        f.write(("\n".join(out) + "\n").encode("ascii"))
    os._exit(0)
