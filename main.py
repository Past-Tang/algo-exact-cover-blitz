import os

_M64 = 0xFFFFFFFFFFFFFFFF
_BIT = {str(c).encode(): 1 << c for c in range(30)}
_CTOP = [0] + [1 << (65 * c + 64) for c in range(30)]

_TM1 = (((1 << 512) - 1) // 0xFFFFFFFF) * 0xFFFF0000
_TM2 = ((((1 << 256) - 1) // 0xFFFFFFFF) * 0xFF00FF00) * (1 | (1 << 512))
_TM3 = ((((1 << 128) - 1) // 0xFFFFFFFF) * 0xF0F0F0F0) * (((1 << 1024) - 1) // ((1 << 256) - 1))
_TM4 = ((((1 << 64) - 1) // 0xFFFFFFFF) * 0xCCCCCCCC) * (((1 << 1024) - 1) // ((1 << 128) - 1))
_TM5 = 0xAAAAAAAA * (((1 << 1024) - 1) // ((1 << 64) - 1))

_LONE = [0] * 31
_LSUB = [0] * 31
_LTOP = [0] * 31
_a = 0
for _c in range(30):
    _a |= 1 << (65 * _c)
    _LONE[_c + 1] = _a
    _t = _a << 64
    _LTOP[_c + 1] = _t
    _LSUB[_c + 1] = _t - _a


def _t32(x):
    t = (x ^ (x >> 496)) & _TM1; x ^= t ^ (t << 496)
    t = (x ^ (x >> 248)) & _TM2; x ^= t ^ (t << 248)
    t = (x ^ (x >> 124)) & _TM3; x ^= t ^ (t << 124)
    t = (x ^ (x >> 62)) & _TM4; x ^= t ^ (t << 62)
    t = (x ^ (x >> 31)) & _TM5; x ^= t ^ (t << 31)
    return x


def _fmt(bits, oid):
    ans = []
    if oid is None:
        while bits:
            rb = bits & -bits
            bits ^= rb
            ans.append(str(rb.bit_length() - 1))
    else:
        while bits:
            rb = bits & -bits
            bits ^= rb
            ans.append(str(oid[rb.bit_length() - 1]))
    return " ".join(ans)


def _solve_instance(R, C, lines, start):
    bg = _BIT.__getitem__
    full = (1 << C) - 1

    m0 = sum(map(bg, lines[start].split()))
    if m0 == full:
        return "0"
    if R == 1:
        return "-1"

    raw_masks = [m0] + [sum(map(bg, ln.split())) for ln in lines[start + 1 : start + R]]
    row_masks = list(dict.fromkeys(raw_masks))
    n = len(row_masks)
    if n == 1:
        return "-1"
    if n == R:
        oid = None
    else:
        first = {}
        for i, m in enumerate(raw_masks):
            if m not in first:
                first[m] = i
        oid = [first[m] for m in row_masks]

    # 32x32 SWAR bit-matrix transpose -> column bitmasks + 65-bit SIMD packed matrix
    m_lo = 0
    for m in row_masks[31::-1]:
        m_lo = (m_lo << 32) | m
    t_lo = _t32(m_lo)
    t_hi = 0
    if n > 32:
        m_hi = 0
        for m in row_masks[:31:-1]:
            m_hi = (m_hi << 32) | m
        t_hi = _t32(m_hi)

    col_rows = [0] * (C + 1)
    col_pack = 0
    sh = 0
    if t_hi:
        for c in range(C):
            c5 = c << 5
            cr = ((t_lo >> c5) & 0xFFFFFFFF) | (((t_hi >> c5) & 0xFFFFFFFF) << 32)
            if not cr:
                return "-1"
            col_rows[c + 1] = cr
            col_pack |= cr << sh
            sh += 65
    else:
        for c in range(C):
            cr = (t_lo >> (c << 5)) & 0xFFFFFFFF
            if not cr:
                return "-1"
            col_rows[c + 1] = cr
            col_pack |= cr << sh
            sh += 65

    m64 = _M64
    l_one = _LONE[C]
    l_sub = _LSUB[C]
    l_top = _LTOP[C]
    ctop = _CTOP
    all_av = (1 << n) - 1
    compat_pack = [0] * n
    row_top = [0] * n

    def ensure(r):
        conf = rt = 0
        tm = row_masks[r]
        while tm:
            b = tm & -tm
            tm ^= b
            idx = b.bit_length()
            conf |= col_rows[idx]
            rt |= ctop[idx]
        row_top[r] = rt
        cp = (all_av ^ conf) * l_one
        compat_pack[r] = cp
        return rt, cp

    def prop_outer(u, atop, av, M, ans, wit, check_dead):
        while u:
            mm1 = M + l_sub
            if check_dead and (mm1 & atop) != atop:
                return -1, 0, 0, 0, 0, 0
            x_chk = ((M & mm1) + l_sub) & atop
            if x_chk == atop:
                break
            frb = (M >> ((atop ^ x_chk).bit_length() - 65)) & m64
            fr = frb.bit_length() - 1
            ans |= frb
            u ^= row_masks[fr]
            wit ^= frb
            if not u:
                return 0, 0, 0, 0, ans, wit
            rt = row_top[fr]
            if rt:
                cp = compat_pack[fr]
            else:
                rt, cp = ensure(fr)
            atop ^= rt
            av &= cp & m64
            M &= cp
        return u, atop, av, M, ans, wit

    u, atop, av, M, ans_bits, _ = prop_outer(full, l_top, all_av, col_pack, 0, 0, True)
    if u < 0:
        return "-1"
    if not u:
        return _fmt(ans_bits, oid)

    dead = set()

    def find_one(
        u_s, at_s, M_s, Mm1_s,
        _rm=row_masks, _rt=row_top, _cp=compat_pack, _ens=ensure,
        _sub=l_sub, _m64=m64, _dead=dead, _dadd=dead.add,
    ):
        if _dead and u_s in _dead:
            return 0
        st_node = []
        st_cand = []
        sn_app, sn_pop = st_node.append, st_node.pop
        sc_app, sc_pop = st_cand.append, st_cand.pop
        u0 = u_c = u_s
        at_c, M_c, M_m1, sol_c = at_s, M_s, Mm1_s, 0
        need_expand = True

        while True:
            if need_expand:
                ok = True
                while True:
                    M1 = M_c & M_m1
                    M1_m1 = M1 + _sub
                    x_chk = M1_m1 & at_c
                    if x_chk != at_c:
                        rb = (M_c >> ((at_c ^ x_chk).bit_length() - 65)) & _m64
                        r = rb.bit_length() - 1
                        sol_c |= rb
                        u_c ^= _rm[r]
                        if not u_c:
                            return sol_c
                        rt = _rt[r]
                        if rt:
                            cp = _cp[r]
                        else:
                            rt, cp = _ens(r)
                        at_c ^= rt
                        M_c &= cp
                        M_m1 = M_c + _sub
                        if (M_m1 & at_c) != at_c:
                            ok = False
                            break
                        continue

                    M2 = M1 & M1_m1
                    M2_m1 = M2 + _sub
                    x2 = M2_m1 & at_c
                    if x2 != at_c:
                        cands = (M_c >> ((at_c ^ x2).bit_length() - 65)) & _m64
                        break
                    Mk, Mk_m1 = M2, M2_m1
                    while True:
                        Mk &= Mk_m1
                        Mk_m1 = Mk + _sub
                        xk = Mk_m1 & at_c
                        if xk != at_c:
                            cands = (M_c >> ((at_c ^ xk).bit_length() - 65)) & _m64
                            break
                    break

                if ok and not (_dead and u_c != u0 and u_c in _dead):
                    sn_app((u0, u_c, at_c, M_c, sol_c))
                    sc_app(cands)
                need_expand = False

            if not st_cand:
                return 0

            cands = st_cand[-1]
            if not cands:
                fu0, fuc, _, _, _ = sn_pop()
                sc_pop()
                _dadd(fuc)
                if fuc != fu0:
                    _dadd(fu0)
                continue

            rb = cands & -cands
            st_cand[-1] = cands ^ rb
            r = rb.bit_length() - 1
            _, fuc, fat, fM, fsol = st_node[-1]
            nu = fuc ^ _rm[r]
            if not nu:
                return fsol | rb
            if _dead and nu in _dead:
                continue
            rt = _rt[r]
            if rt:
                cp = _cp[r]
            else:
                rt, cp = _ens(r)
            nM = fM & cp
            nat = fat ^ rt
            nM_m1 = nM + _sub
            if (nM_m1 & nat) != nat:
                continue
            u0 = u_c = nu
            at_c, M_c, M_m1, sol_c = nat, nM, nM_m1, fsol | rb
            need_expand = True

    # Node-budgeted speculative prefix tries (up to 3 smallest rows)
    witness = tries = 0
    while tries < 3 and av and u:
        tries += 1
        rb = av & -av
        r = rb.bit_length() - 1
        nu = u ^ row_masks[r]
        if not nu:
            return _fmt(ans_bits | rb, oid)
        rt = row_top[r]
        cp = compat_pack[r] if rt else ensure(r)[1]
        rt = row_top[r]
        av ^= rb
        M ^= rt >> (64 - r)
        if not (dead and nu in dead):
            nM = M & cp
            nat = atop ^ rt
            nM_m1 = nM + l_sub
            if (nM_m1 & nat) == nat:
                sub = find_one(nu, nat, nM, nM_m1)
                if sub:
                    ans_bits |= rb
                    u, atop, av, M, witness = nu, nat, av & cp & m64, nM, sub
                    break
                if len(dead) >= 16:
                    tries = 3

        u, atop, av, M, ans_bits, _ = prop_outer(u, atop, av, M, ans_bits, 0, True)
        if u < 0:
            return "-1"
        if not u:
            return _fmt(ans_bits, oid)

    if not witness:
        if not av:
            return "-1"
        mm1 = M + l_sub
        if (mm1 & atop) != atop:
            return "-1"
        witness = find_one(u, atop, M, mm1)
        if not witness:
            return "-1"
    else:
        u, atop, av, M, ans_bits, witness = prop_outer(u, atop, av, M, ans_bits, witness, False)
        if not u:
            return _fmt(ans_bits, oid)

    # Witness-Guided Lex-First outer loop with instant outer SWAR unit propagation
    while u:
        w_bit = witness & -witness
        cands = av & (w_bit - 1)
        picked = False
        while cands:
            rb = cands & -cands
            cands ^= rb
            av ^= rb
            r = rb.bit_length() - 1
            nu = u ^ row_masks[r]
            if not nu:
                return _fmt(ans_bits | rb, oid)
            rt = row_top[r]
            cp = compat_pack[r] if rt else ensure(r)[1]
            rt = row_top[r]
            M ^= rt >> (64 - r)
            if not (dead and nu in dead):
                nM = M & cp
                nat = atop ^ rt
                nM_m1 = nM + l_sub
                if (nM_m1 & nat) == nat:
                    sub = find_one(nu, nat, nM, nM_m1)
                    if sub:
                        ans_bits |= rb
                        u, atop, av, M, witness, picked = nu, nat, av & cp & m64, nM, sub, True
                        break

            u, atop, av, M, ans_bits, witness = prop_outer(u, atop, av, M, ans_bits, witness, False)
            cands &= av
            if not u:
                return _fmt(ans_bits, oid)
            if not (witness & w_bit):
                picked = True
                break

        if not picked and u:
            r = w_bit.bit_length() - 1
            ans_bits |= w_bit
            u ^= row_masks[r]
            if not u:
                break
            rt = row_top[r]
            cp = compat_pack[r] if rt else ensure(r)[1]
            atop ^= row_top[r]
            av = (av ^ w_bit) & cp & m64
            M &= cp
            witness ^= w_bit

        if u:
            u, atop, av, M, ans_bits, witness = prop_outer(u, atop, av, M, ans_bits, witness, False)

    return _fmt(ans_bits, oid)


def solve_bytes(raw):
    lines = raw.splitlines()
    T = int(lines[0])
    idx = 1
    out = []
    for _ in range(T):
        rc = lines[idx].split()
        R = int(rc[0])
        C = int(rc[1])
        idx += 1
        out.append(_solve_instance(R, C, lines, idx))
        idx += R
    return ("\n".join(out) + "\n").encode("ascii")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = os.listdir(in_dir)
    in_name = files[0]
    for fn in files:
        if fn.endswith(".in"):
            in_name = fn
            break
    with open(os.path.join(in_dir, in_name), "rb") as f:
        raw = f.read()
    res = solve_bytes(raw)
    out_name = in_name[:-3] + ".out" if in_name.endswith(".in") else in_name + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as f:
        f.write(res)


if __name__ == "__main__":
    main()
