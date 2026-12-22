"""Self-similar 1D spherical bag-EoS (cs^2 = 1/3) fluid profile solver.

Computes exact fluid regimes (subsonic deflagration, supersonic hybrid, weak
detonation), Chapman-Jouguet velocity v_CJ(alpha), single-bubble kinetic-energy
efficiency kappa_xi(alpha, vw), kinetic-energy fraction K_xi = kappa_xi*alpha/(1+alpha),
and 5%-95% kinetic-energy shell thickness dsh/vw following Espinosa, Konstandin,
No, and Servant (JCAP 06 (2010) 028).
"""
import math
import numpy as np
from scipy.integrate import solve_ivp

CS2 = 1.0 / 3.0
CS = math.sqrt(CS2)


def mu(a, b):
    return (a - b) / (1.0 - a * b)


def v_cj(alpha):
    return (CS + math.sqrt(alpha * alpha + 2.0 * alpha / 3.0)) / (1.0 + alpha)


def v_minus_det(vp, alpha):
    a_val = 3.0 * (1.0 + alpha) * vp + (1.0 - 3.0 * alpha) / vp
    return (a_val + math.sqrt(max(0.0, a_val * a_val - 12.0))) / 6.0


def v_plus_def(vm, alpha):
    c_val = 3.0 * vm + 1.0 / vm
    return (c_val - math.sqrt(max(0.0, c_val * c_val - 12.0 * (1.0 + alpha) * (1.0 - 3.0 * alpha)))) / (
        6.0 * (1.0 + alpha)
    )


def w_ratio(vp, vm):
    return vp * (1.0 - vm * vm) / (vm * (1.0 - vp * vp))


def integrate_deflag(vw, vp, alpha_n, max_step=0.002, rtol=1e-10, atol=1e-13):
    va0 = mu(vw, vp)
    if va0 <= 0.0 or va0 >= vw:
        return None

    def rhs(xi, y):
        v, _ = y
        v = max(v, 0.0)
        denom = (xi - v) ** 2 - CS2 * (1.0 - xi * v) ** 2
        if denom >= -1e-13:
            return [0.0, 0.0]
        dv = 2.0 * v * CS2 * (1.0 - v * v) * (1.0 - xi * v) / (xi * denom)
        dlogw = 4.0 * mu(xi, v) * dv / (1.0 - v * v)
        return [dv, dlogw]

    def ev_shock(xi, y):
        return xi * mu(xi, max(y[0], 0.0)) - CS2

    ev_shock.terminal = True
    ev_shock.direction = 1.0
    sol = solve_ivp(rhs, [vw, 0.9999], [va0, 0.0], events=[ev_shock], max_step=max_step, rtol=rtol, atol=atol)
    if len(sol.t_events[0]) == 0:
        return None
    xi_sh = float(sol.t_events[0][0])
    v_sh = max(0.0, float(sol.y_events[0][0][0]))
    logw_sh = float(sol.y_events[0][0][1])
    v2 = mu(xi_sh, v_sh)
    w_in_over_wn = (xi_sh * (1.0 - v2 * v2)) / (v2 * (1.0 - xi_sh * xi_sh))
    w_plus_over_wn = w_in_over_wn * math.exp(-logw_sh)
    return alpha_n / w_plus_over_wn, sol, w_plus_over_wn, xi_sh, v_sh, va0


def solve_rarefaction(vw, vb0, w_b, max_step=0.002, rtol=1e-10, atol=1e-13):
    if vb0 <= 1e-15:
        return np.array([vw]), np.array([0.0]), np.array([w_b])

    def rhs(xi, y):
        v, _ = y
        if v <= 0.0:
            return [0.0, 0.0]
        denom = (xi - v) ** 2 - CS2 * (1.0 - xi * v) ** 2
        if denom <= 1e-13:
            return [0.0, 0.0]
        dv = 2.0 * v * CS2 * (1.0 - v * v) * (1.0 - xi * v) / (xi * denom)
        dlogw = 4.0 * mu(xi, v) * dv / (1.0 - v * v)
        return [dv, dlogw]

    def ev_zero(xi, y):
        return y[0]

    ev_zero.terminal = True
    ev_zero.direction = -1.0
    if abs(mu(vw, vb0) - CS) < 1e-7:
        c1 = 1.0 - vw * vw
        c2 = 1.0 - vb0 * vb0
        c3 = vb0 * CS * c2 * (1.0 - vw * vb0) / vw
        slope = (c2 + math.sqrt(c2 * c2 + 4.0 * c1 * c3)) / (2.0 * c1)
        dx = 1e-4
        xi0 = vw - dx
        v0 = vb0 - slope * dx
        logw0 = math.log(w_b) + 4.0 * CS * (v0 - vb0) / c2
        sol = solve_ivp(rhs, [xi0, CS], [v0, logw0], events=[ev_zero], max_step=max_step, rtol=rtol, atol=atol)
        return (
            np.concatenate([sol.t[::-1], [vw]]),
            np.concatenate([np.maximum(sol.y[0][::-1], 0.0), [vb0]]),
            np.concatenate([np.exp(sol.y[1][::-1]), [w_b]]),
        )
    sol = solve_ivp(rhs, [vw, CS], [vb0, math.log(w_b)], events=[ev_zero], max_step=max_step, rtol=rtol, atol=atol)
    return sol.t[::-1], np.maximum(sol.y[0][::-1], 0.0), np.exp(sol.y[1][::-1])


def solve_bubble(alpha_n, vw, max_step=0.0005):
    vcj = v_cj(alpha_n)
    if vw >= vcj:
        mode = "detonation"
        vp = vw
        vm = v_minus_det(vp, alpha_n)
        vb0 = mu(vw, vm)
        w_b = w_ratio(vp, vm)
        xi_all, v_all, w_all = solve_rarefaction(vw, vb0, w_b, max_step=max_step)
        xi_sh = vw
        alpha_plus = alpha_n
        segments = [(xi_all, v_all, w_all)]
    else:
        mode = "hybrid" if vw > CS else "deflagration"
        vm = CS if vw > CS else vw

        def f(ap):
            vpt = v_plus_def(vm, ap)
            if vpt <= 0.0 or vpt >= vw:
                return None
            res = integrate_deflag(vw, vpt, alpha_n, max_step=max_step)
            return None if res is None else res[0] - ap

        ap_hi = min(alpha_n, 1.0 / 3.0 - 1e-7)
        lo, hi = 1e-9 * alpha_n, ap_hi
        if f(hi) is None:
            for frac in np.linspace(0.99, 0.05, 40):
                val = f(frac * ap_hi)
                if val is not None and val <= 0.0:
                    hi = frac * ap_hi
                    break
        if f(lo) is None:
            for ap in np.geomspace(1e-6 * alpha_n, hi * 0.99, 40):
                val = f(ap)
                if val is not None and val > 0.0:
                    lo = ap
                    break
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            val = f(mid)
            if val is None or val <= 0.0:
                hi = mid
            else:
                lo = mid
            if hi - lo < 1e-13 * max(1.0, hi):
                break
        alpha_plus = 0.5 * (lo + hi)
        vp = v_plus_def(vm, alpha_plus)
        res = integrate_deflag(vw, vp, alpha_n, max_step=max_step)
        if res is None:
            raise RuntimeError(f"Failed to converge for alpha={alpha_n}, vw={vw}")
        ap_chk, sol_a, w_plus, xi_sh, _, _ = res
        if abs(ap_chk - alpha_plus) > 1e-7:
            raise RuntimeError(f"Shooting residual too large: {ap_chk - alpha_plus}")
        if mode == "hybrid":
            w_b = w_plus * w_ratio(vp, CS)
            xi_r, v_r, w_r = solve_rarefaction(vw, mu(vw, CS), w_b, max_step=max_step)
            # Integrate rarefaction ([cs, vw]) and deflagration ([vw, xi_sh]) separately
            # so duplicate xi = vw points can never be swapped across the wall discontinuity.
            segments = [
                (xi_r, v_r, w_r),
                (sol_a.t, sol_a.y[0], w_plus * np.exp(sol_a.y[1])),
            ]
        else:
            segments = [(sol_a.t, sol_a.y[0], w_plus * np.exp(sol_a.y[1]))]

    integ_total = 0.0
    xi_parts = []
    cum_parts = []
    cum_offset = 0.0
    for xi_seg, v_seg, w_seg in segments:
        order = np.argsort(xi_seg, kind="mergesort")
        xi_s, v_s, w_s = xi_seg[order], v_seg[order], w_seg[order]
        integ_s = xi_s ** 2 * w_s * (v_s ** 2 / (1.0 - v_s ** 2))
        integ_total += float(np.trapezoid(integ_s, xi_s))
        seg_cum = np.concatenate([[0.0], np.cumsum(0.5 * (integ_s[:-1] + integ_s[1:]) * np.diff(xi_s))])
        if xi_parts and xi_s[0] == xi_parts[-1][-1]:
            xi_parts.append(xi_s[1:])
            cum_parts.append(cum_offset + seg_cum[1:])
        else:
            xi_parts.append(xi_s)
            cum_parts.append(cum_offset + seg_cum)
        cum_offset += float(seg_cum[-1])
    kappa = (4.0 / (alpha_n * vw ** 3)) * integ_total
    k_xi = kappa * alpha_n / (1.0 + alpha_n)
    xi_joined = np.concatenate(xi_parts)
    cum = np.concatenate(cum_parts) / cum_offset
    dsh = float((np.interp(0.95, cum, xi_joined) - np.interp(0.05, cum, xi_joined)) / vw)
    return {
        "mode": mode,
        "v_cj": vcj,
        "alpha_plus": float(alpha_plus),
        "vp": float(vp),
        "vm": float(vm),
        "kappa_xi": kappa,
        "K_xi": float(k_xi),
        "xi_sh_over_vw": float(xi_sh / vw),
        "dsh_over_vw": dsh,
    }
