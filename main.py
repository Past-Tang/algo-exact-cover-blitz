# Exact Cover Blitz (R <= 64, C <= 30) — 65-bit SWAR Lane Solver + Witness-Guided Lex-First Search.
# Direct 65-bit lane row masks, shift-OR bit-matrix packing, 5-step SWAR conflict folding,
# unit-propagation unique-completion shortcut, monotonic dead-state cache, and fast process exit.
import os

_M64 = 0xFFFFFFFFFFFFFFFF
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
    row_top = list(dict.fromkeys(raw_top))
    n = len(row_top)
    if n == 1:
        return "-1"
    oid = None if n == R else [raw_top.index(m) for m in row_top]

    col_pack = 0
    for m in reversed(row_top):
        col_pack = (col_pack << 1) | m
    col_pack >>= 64

    m64 = _M64
    l_sub = l_top - l_one
    all_av = (1 << n) - 1
    compat = [0] * n

    def ensure(r, _rt=row_top, _cp=col_pack, _aav=all_av, _lo=l_one, _m64=m64, _ck=compat):
        rt = _rt[r]
        x = _cp & (rt - (rt >> 64))
        x |= x >> 1040
        x |= x >> 520
        x |= x >> 260
        x |= x >> 130
        x |= x >> 65
        ck = (_aav ^ (x & _m64)) * _lo
        _ck[r] = ck
        return ck

    atop = l_top
    av = all_av
    M = col_pack
    ans_bits = witness = 0

    def prop():
        nonlocal atop, av, M, ans_bits, witness
        while atop:
            mm1 = M + l_sub
            if not witness and (mm1 & atop) != atop:
                return False
            xc = ((M & mm1) + l_sub) & atop
            if xc == atop:
                return True
            frb = (M >> ((atop ^ xc).bit_length() - 65)) & m64
            fr = frb.bit_length() - 1
            ans_bits |= frb
            witness ^= witness & frb
            atop ^= row_top[fr]
            if not atop:
                return True
            cp = compat[fr] or ensure(fr)
            av &= cp & m64
            M &= cp
        return True

    if not prop():
        return "-1"

    dead = set()
    dadd = dead.add

    def find_one(at0, M_c, M_m1):
        at_c = at0
        forced = 0
        while True:
            M1 = M_c & M_m1
            M1_m1 = M1 + l_sub
            xc = M1_m1 & at_c
            if xc != at_c:
                rb = (M_c >> ((at_c ^ xc).bit_length() - 65)) & m64
                r = rb.bit_length() - 1
                forced |= rb
                at_c ^= row_top[r]
                if not at_c:
                    return -forced
                M_c &= compat[r] or ensure(r)
                M_m1 = M_c + l_sub
                if (M_m1 & at_c) != at_c:
                    return 0
                continue
            while True:
                M1 &= M1_m1
                M1_m1 = M1 + l_sub
                xc = M1_m1 & at_c
                if xc != at_c:
                    cands = (M_c >> ((at_c ^ xc).bit_length() - 65)) & m64
                    break
            break

        if dead and at_c != at0 and at_c in dead:
            return 0

        while cands:
            rb = cands & -cands
            cands ^= rb
            r = rb.bit_length() - 1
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

        dadd(at_c)
        if at_c != at0:
            dadd(at0)
        return 0

    tries = 0
    while atop:
        if witness:
            w_bit = witness & -witness
            cands = av & (w_bit - 1)
        elif tries < 3 and av and len(dead) < 16:
            tries += 1
            w_bit = 0
            cands = av & -av
        else:
            if not av:
                return "-1"
            mm1 = M + l_sub
            if (mm1 & atop) != atop:
                return "-1"
            witness = find_one(atop, M, mm1)
            if not witness:
                return "-1"
            if witness < 0:
                ans_bits |= -witness
                break
            continue

        while cands:
            rb = cands & -cands
            cands ^= rb
            av ^= rb
            r = rb.bit_length() - 1
            rt = row_top[r]
            nat = atop ^ rt
            if not nat:
                ans_bits |= rb
                atop = 0
                break
            M ^= rt >> (64 - r)
            if not (dead and nat in dead):
                cp = compat[r] or ensure(r)
                nM = M & cp
                nM_m1 = nM + l_sub
                if (nM_m1 & nat) == nat:
                    sub = find_one(nat, nM, nM_m1)
                    if sub:
                        ans_bits |= rb
                        if sub < 0:
                            ans_bits |= -sub
                            atop = 0
                            break
                        atop, av, M, witness = nat, av & cp & m64, nM, sub
                        prop()
                        break
            if not prop():
                return "-1"
            if not atop:
                break
            cands &= av
            if w_bit and not (witness & w_bit):
                break
        else:
            if w_bit and atop:
                r = w_bit.bit_length() - 1
                ans_bits |= w_bit
                atop ^= row_top[r]
                if not atop:
                    break
                cp = compat[r] or ensure(r)
                av = (av ^ w_bit) & cp & m64
                M &= cp
                witness ^= w_bit
                prop()

    out = []
    while ans_bits:
        rb = ans_bits & -ans_bits
        ans_bits ^= rb
        r = rb.bit_length() - 1
        out.append(str(r if oid is None else oid[r]))
    return " ".join(out)


def solve_bytes(raw):
    lines = raw.splitlines()
    idx = 1
    out = []
    for _ in range(int(lines[0])):
        R, C = map(int, lines[idx].split())
        idx += 1
        out.append(_solve(R, C, lines, idx))
        idx += R
    return ("\n".join(out) + "\n").encode("ascii")


if __name__ == "__main__":
    env = os.environ.get
    in_dir = env("MAKEFUN_INPUT_DIR", "/input")
    out_dir = env("MAKEFUN_OUTPUT_DIR", "/output")
    files = os.listdir(in_dir)
    name = next((f for f in files if f.endswith(".in")), files[0])
    with open(f"{in_dir}/{name}", "rb") as f:
        res = solve_bytes(f.read())
    stem = name[:-3] if name.endswith(".in") else name
    with open(f"{out_dir}/{stem}.out", "wb") as f:
        f.write(res)
    os._exit(0)
