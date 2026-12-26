import numpy as np
import rebound
import time
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import fsolve, brentq

# ==================================================
# 【与 MATLAB 完全一致】物理常数与单位换算
# ==================================================
AU = 1.495978707e11
G = 6.67430e-11
M_sun = 1.9891e30
year = 365.25 * 24 * 3600
c = 299792458

c_AU_year = c * year / AU
M1 = 4.261e6 * M_sun
M2 = 14 * M_sun
GM_sgrA = G * (M1 + M2) * (year ** 2) / (AU ** 3)
c2_AU_year = c_AU_year ** 2
GM_sgrA_c2_AU_year = GM_sgrA / c2_AU_year

r_min_singular = 1e6 / AU
eps_rag = 1e-6

# ==================================================
# 工具函数
# ==================================================
def clamp(val, min_val, max_val):
    return np.maximum(np.minimum(val, max_val), min_val)

def smoothdata_movmean(A, window):
    """等价MATLAB smoothdata(A,'movmean',window)，边界用实际点，不补零"""
    A = np.asarray(A, dtype=float)
    n = len(A)
    out = np.empty(n)
    left = (window - 1) // 2
    right = window - 1 - left
    for i in range(n):
        s = max(0, i - left)
        e = min(n, i + right + 1)
        out[i] = np.mean(A[s:e])
    return out

def islocalmin(A, min_sep=1):
    """等价MATLAB islocalmin(A,'MinSeparation',min_sep)"""
    A = np.asarray(A, dtype=float)
    n = len(A)
    is_min = np.zeros(n, dtype=bool)
    for i in range(1, n - 1):
        if A[i] < A[i-1] and A[i] < A[i+1]:
            is_min[i] = True
    if min_sep > 1:
        cand = np.where(is_min)[0]
        if len(cand) > 0:
            order = np.argsort(A[cand])
            selected = []
            for idx in order:
                ci = cand[idx]
                if all(abs(ci - s) >= min_sep for s in selected):
                    selected.append(ci)
            is_min[:] = False
            if selected:
                is_min[selected] = True
    return is_min

def islocalmax(A, min_sep=1):
    """等价MATLAB islocalmax(A,'MinSeparation',min_sep)"""
    A = np.asarray(A, dtype=float)
    n = len(A)
    is_max = np.zeros(n, dtype=bool)
    for i in range(1, n - 1):
        if A[i] > A[i-1] and A[i] > A[i+1]:
            is_max[i] = True
    if min_sep > 1:
        cand = np.where(is_max)[0]
        if len(cand) > 0:
            order = np.argsort(-A[cand])
            selected = []
            for idx in order:
                ci = cand[idx]
                if all(abs(ci - s) >= min_sep for s in selected):
                    selected.append(ci)
            is_max[:] = False
            if selected:
                is_max[selected] = True
    return is_max

def safe_brentq(f, a, b, t_min, t_max):
    """
    局部受限安全求根：仅在数据范围内小范围扩展，禁止跨轨道外推。
    先校验原区间符号，异号直接求解；否则逐步小范围扩展，仍限制在[t_min, t_max]内。
    """
    try:
        fa, fb = f(a), f(b)
        if fa * fb < 0.0:
            return brentq(f, a, b)
    except Exception:
        pass

    # 有限局部扩展，严格限制在数据时间范围内
    for factor in (0.3, 0.5, 1.0):
        span = b - a
        aa = max(a - span * factor, t_min)
        bb = min(b + span * factor, t_max)
        if aa >= bb:
            continue
        try:
            faa, fbb = f(aa), f(bb)
            if faa * fbb < 0.0:
                return brentq(f, aa, bb)
        except Exception:
            continue
    return None

# ==================================================
# 1PN自洽初始值求解（对齐MATLAB fsolve）
# ==================================================
def solve_1pn_peri(e_val, a_AU):
    """求解1PN自洽近心点(r,v)，与MATLAB fsolve逻辑完全一致"""
    E_target = -GM_sgrA / (2 * a_AU)
    J_target = np.sqrt(GM_sgrA * a_AU * (1 - e_val**2))

    def eqs(x):
        r, v = x
        if r <= 1e-10 or v < 0:
            return [1e10, 1e10]
        E = (v**2 / 2 - GM_sgrA / r +
             (1 / c2_AU_year) * (3 * v**4 / 8 +
                                  3 * GM_sgrA * v**2 / (2 * r) +
                                  0.5 * (GM_sgrA / r)**2))
        J = r * v * (1 + (1 / c2_AU_year) * (v**2 / 2 + 3 * GM_sgrA / r))
        return [(E - E_target) / abs(E_target), (J - J_target) / J_target]

    r0 = a_AU * (1 - e_val)
    v0 = np.sqrt(GM_sgrA * (1 + e_val) / r0)
    sol = fsolve(eqs, [r0, v0], xtol=1e-12)
    return float(sol[0]), float(sol[1])

def solve_1pn_apo(e_val, a_AU):
    """求解1PN自洽远心点r，与MATLAB fsolve逻辑完全一致"""
    E_target = -GM_sgrA / (2 * a_AU)
    J_target = np.sqrt(GM_sgrA * a_AU * (1 - e_val**2))

    def eqs(x):
        r, v = x
        if r <= 1e-10 or v < 0:
            return [1e10, 1e10]
        E = (v**2 / 2 - GM_sgrA / r +
             (1 / c2_AU_year) * (3 * v**4 / 8 +
                                  3 * GM_sgrA * v**2 / (2 * r) +
                                  0.5 * (GM_sgrA / r)**2))
        J = r * v * (1 + (1 / c2_AU_year) * (v**2 / 2 + 3 * GM_sgrA / r))
        return [(E - E_target) / abs(E_target), (J - J_target) / J_target]

    r0 = a_AU * (1 + e_val)
    v0 = np.sqrt(GM_sgrA * (1 - e_val) / r0)
    sol = fsolve(eqs, [r0, v0], xtol=1e-12)
    return float(sol[0])

# ==================================================
# 开普勒轨道要素
# ==================================================
def kepler_elements(st, GM):
    x, y, z, vx, vy, vz = st
    r_vec = np.array([x, y, z])
    v_vec = np.array([vx, vy, vz])
    r_mag = np.linalg.norm(r_vec)
    v_mag = np.linalg.norm(v_vec)

    if r_mag < 1e-6 or v_mag < 1e-6:
        return np.nan, np.nan, np.nan, np.nan, np.nan, np.nan

    L = np.cross(r_vec, v_vec)
    L_mag = np.linalg.norm(L)
    if L_mag < 1e-6:
        return np.inf, 1.0, 0.0, 0.0, 0.0, 0.0

    e_vec = np.cross(v_vec, L) / GM - r_vec / r_mag
    e = np.linalg.norm(e_vec)
    e = max(e, 1e-6)

    a = 1 / (2 / r_mag - v_mag ** 2 / GM)
    i = np.arccos(clamp(L[2] / L_mag, -1 + 1e-12, 1 - 1e-12))

    K = np.array([0, 0, 1])
    n = np.cross(K, L)
    n_mag = np.linalg.norm(n)
    if n_mag < 1e-12:
        Omega = 0.0
    else:
        Omega = np.arccos(clamp(n[0] / n_mag, -1 + 1e-12, 1 - 1e-12))
        if n[1] < 0:
            Omega = 2 * np.pi - Omega

    if n_mag < 1e-12:
        omega = np.arccos(clamp(e_vec[0] / e, -1 + 1e-12, 1 - 1e-12))
        if e_vec[1] < 0:
            omega = 2 * np.pi - omega
    else:
        omega = np.arccos(clamp(np.dot(n, e_vec) / (n_mag * e), -1 + 1e-12, 1 - 1e-12))
        if e_vec[2] < 0:
            omega = 2 * np.pi - omega
    if e < 1e-12:
        omega = 0.0

    f = np.arccos(clamp(np.dot(e_vec, r_vec) / (e * r_mag), -1 + 1e-12, 1 - 1e-12))
    if np.dot(r_vec, v_vec) < 0:
        f = 2 * np.pi - f
    if e < 1e-12:
        f = 0.0

    return a, e, i, Omega, omega, f

# ==================================================
# 1PN加速度（对齐MATLAB rigrd）
# ==================================================
def rigrd(t, st):
    x, y, z, vx, vy, vz = st
    r = np.sqrt(x**2 + y**2 + z**2)
    r = max(max(r, r_min_singular), eps_rag)
    r3 = r ** 3
    r2 = r ** 2
    v2 = vx**2 + vy**2 + vz**2
    vr = (x * vx + y * vy + z * vz) / r

    ax = -GM_sgrA * x / r3
    ay = -GM_sgrA * y / r3
    az = -GM_sgrA * z / r3

    c2 = c_AU_year ** 2
    GM_c2r = GM_sgrA / (c2 * r)
    GM_c2r2 = GM_sgrA / (c2 * r2)

    ax_1PN = ax * (1 - 4 * GM_c2r + v2 / c2) + 4 * GM_c2r2 * vr * vx
    ay_1PN = ay * (1 - 4 * GM_c2r + v2 / c2) + 4 * GM_c2r2 * vr * vy
    az_1PN = az * (1 - 4 * GM_c2r + v2 / c2) + 4 * GM_c2r2 * vr * vz

    return np.array([vx, vy, vz, ax_1PN, ay_1PN, az_1PN])

# ==================================================
# REBOUND IAS15 附加1PN力回调
# ==================================================
def pn1_additional_force(sim):
    ps = sim.contents.particles
    bh = ps[0]
    star = ps[1]
    st = np.array([
        star.x - bh.x, star.y - bh.y, star.z - bh.z,
        star.vx - bh.vx, star.vy - bh.vy, star.vz - bh.vz
    ])
    dst = rigrd(sim.contents.t, st)
    r = np.linalg.norm(st[:3])
    r = max(r, r_min_singular)
    ax_N = -GM_sgrA * st[0] / r**3
    ay_N = -GM_sgrA * st[1] / r**3
    az_N = -GM_sgrA * st[2] / r**3
    star.ax += dst[3] - ax_N
    star.ay += dst[4] - ay_N
    star.az += dst[5] - az_N

# ==================================================
# 旋转矩阵（修正：Omega_deg = 228.171）
# ==================================================
def rot_x(angle):
    return np.array([[1, 0, 0],
                     [0, np.cos(angle), np.sin(angle)],
                     [0, -np.sin(angle), np.cos(angle)]])
def rot_z(angle):
    return np.array([[np.cos(angle), -np.sin(angle), 0],
                     [np.sin(angle), np.cos(angle), 0],
                     [0, 0, 1]])

i_deg = 134.567
Omega_deg = 228.171   # 修正笔误：28.171 → 228.171
omega_deg = 66.263
i_rad = np.deg2rad(i_deg)
Omega_rad = np.deg2rad(Omega_deg)
omega_rad = np.deg2rad(omega_deg)
R_total = rot_z(omega_rad) @ rot_x(i_rad) @ rot_z(Omega_rad)

# ==================================================
# 单偏心率 IAS15 积分主函数【严格对齐MATLAB】
# ==================================================
def run_ias15_single_e(e_val, params, n_orbits=1000):
    a_AU = params['a_AU']
    opts = params['opts']
    T_nodes = params['T_nodes']

    # ========== 1. 1PN自洽初始值与理论基准 ==========
    r_min_exact, v_peri_exact = solve_1pn_peri(e_val, a_AU)
    r_max_exact = solve_1pn_apo(e_val, a_AU)

    # 初值自洽残差（对齐MATLAB res_E / res_J）
    E_target = -GM_sgrA / (2 * a_AU)
    J_target = np.sqrt(GM_sgrA * a_AU * (1 - e_val**2))
    v2_init = v_peri_exact ** 2
    E_1PN_init = v2_init / 2 - GM_sgrA / r_min_exact + \
                 (1 / c2_AU_year) * (3 * v2_init**2 / 8 +
                                     3 * GM_sgrA * v2_init / (2 * r_min_exact) +
                                     0.5 * (GM_sgrA / r_min_exact)**2)
    J_1PN_init = r_min_exact * v_peri_exact * (1 + (1 / c2_AU_year) * (v2_init / 2 + 3 * GM_sgrA / r_min_exact))
    res_E = abs((E_1PN_init - E_target) / E_target)
    res_J = abs((J_1PN_init - J_target) / J_target)

    # 初始条件旋转到轨道平面
    r_tuoyuanchu = np.array([r_min_exact, 0.0, 0.0])
    v_tuoyuanchu = np.array([0.0, v_peri_exact, 0.0])
    r_init_3d = R_total @ r_tuoyuanchu
    v_init_3d = R_total @ v_tuoyuanchu
    st0 = np.concatenate([r_init_3d, v_init_3d])

    # ========== 2. 轨道周期（1PN修正） ==========
    T_Newton = 2 * np.pi * np.sqrt(a_AU ** 3 / GM_sgrA)
    PN_correction = (GM_sgrA / (c2_AU_year * a_AU)) * (1.5 - 0.5 * e_val**2)
    T_1PN = T_Newton * (1 + PN_correction)
    T = T_1PN

    # ========== 3. 步长参数分级（严格对齐MATLAB，修正分母） ==========
    if e_val >= 0.99:
        MaxStep = T / 1200
        InitialStep = T / 15000
    elif e_val >= 0.95:
        MaxStep = T / 800
        InitialStep = T / 10000
    elif e_val >= 0.9:
        MaxStep = T / 500
        InitialStep = T / 5000
    elif e_val >= 0.88:
        MaxStep = T / 200
        InitialStep = T / 2000
    elif e_val >= 0.8:
        MaxStep = T / 200
        InitialStep = T / 1000   
    else:
        MaxStep = T / 200
        InitialStep = T / 200

    MinStep = max(T / 20000, 1e-8)
    InitialStep = max(InitialStep, MinStep)

    # ========== 4. 初始化IAS15 + epsilon兼容处理 ==========
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    sim.dt = InitialStep

    try:
        sim.ri_ias15.epsilon = opts['RelTol']
        print(f"[IAS15] epsilon 设为 {opts['RelTol']}")
    except AttributeError:
        print(f"[IAS15] 当前 REBOUND 未暴露 ri_ias15.epsilon，使用默认 1e-9")

    sim.force_is_velocity_dependent = 1

    sim.add(m=GM_sgrA)
    sim.add(m=0.0, x=st0[0], y=st0[1], z=st0[2],
            vx=st0[3], vy=st0[4], vz=st0[5])
    sim.additional_forces = pn1_additional_force

    # ========== 5. t=0初始记录 + heartbeat去重自适应输出 ==========
    t_list = [0.0]
    pos_list = [st0[:3].copy()]
    vel_list = [st0[3:].copy()]

    def record_step(sim):
        t_now = sim.contents.t
        # 跳过重复/倒退时间点，保证t严格递增
        if t_now <= t_list[-1]:
            return
        ps = sim.contents.particles
        star, bh = ps[1], ps[0]
        t_list.append(t_now)
        pos_list.append([star.x - bh.x, star.y - bh.y, star.z - bh.z])
        vel_list.append([star.vx - bh.vx, star.vy - bh.vy, star.vz - bh.vz])

    sim.heartbeat = record_step

    # ========== 6. 单次积分到底，IAS15自适应步长 ==========
    t_start = time.time()
    sim.integrate(n_orbits * T)
    time_cost = time.time() - t_start

    # ========== 7. 结果数组 + 严格递增自检 + 兜底去重 ==========
    t_arr = np.array(t_list)
    pos_arr = np.array(pos_list)
    vel_arr = np.array(vel_list)

    # 自检：时间序列严格递增
    if not np.all(np.diff(t_arr) > 0):
        bad_idx = np.where(np.diff(t_arr) <= 0)[0]
        print(f"[WARN] t_arr 存在 {len(bad_idx)} 处非严格递增，执行排序去重")
        order = np.argsort(t_arr)
        t_arr_raw = t_arr[order]
        pos_arr_raw = pos_arr[order]
        vel_arr_raw = vel_arr[order]
        _, uniq_idx = np.unique(t_arr_raw, return_index=True)
        t_arr = t_arr_raw[uniq_idx]
        pos_arr = pos_arr_raw[uniq_idx]
        vel_arr = vel_arr_raw[uniq_idx]

    total_steps = len(t_arr) - 1

    x = pos_arr[:, 0]
    y = pos_arr[:, 1]
    z = pos_arr[:, 2]
    vx1 = vel_arr[:, 0]
    vy1 = vel_arr[:, 1]
    vz1 = vel_arr[:, 2]
    r_all = np.sqrt(x**2 + y**2 + z**2)
    vr_all = x * vx1 + y * vy1 + z * vz1

    # ========== 8. 平滑与极值粗定位 ==========
    if e_val >= 0.95:
        r_smooth = r_all.copy()
    elif e_val >= 0.88:
        r_smooth = smoothdata_movmean(r_all, 3)
    else:
        r_smooth = smoothdata_movmean(r_all, 5)

    min_dist_time = T / 2
    locs_jing = []
    last_t_peri = -np.inf
    for k in range(1, len(r_smooth)-1):
        if r_smooth[k] < r_smooth[k-1] and r_smooth[k] < r_smooth[k+1]:
            if t_arr[k] - last_t_peri > min_dist_time:
                locs_jing.append(k)
                last_t_peri = t_arr[k]
    locs_jing = np.array(locs_jing, dtype=int)

    # ========== 9. 【修复】物理一致三次Hermite插值 + 导函数样条 ==========
    # 径向速度 dr/dt = (r·v)/r
    dr_dt = vr_all / r_all

    # 径向距离Hermite插值（位置+径向速度，物理自洽）
    r_interp = CubicHermiteSpline(t_arr, r_all, dr_dt)
    # 构造径向速度导函数样条（用于求根找极值）
    dr_dt_interp = r_interp.derivative()

    # 各分量Hermite插值（位置+速度匹配）
    x_interp = CubicHermiteSpline(t_arr, x, vx1)
    y_interp = CubicHermiteSpline(t_arr, y, vy1)
    z_interp = CubicHermiteSpline(t_arr, z, vz1)
    # 构造各分量速度导函数样条（用于进动角计算）
    vx_interp = x_interp.derivative()
    vy_interp = y_interp.derivative()
    vz_interp = z_interp.derivative()

    t_min_data = t_arr[0]
    t_max_data = t_arr[-1]

    # ========== 10. 近心点精确定位（径向速度零点，安全求根） ==========
    t_jing_period = np.zeros(len(locs_jing))
    for k in range(len(locs_jing)):
        peakIdx = locs_jing[k]
        start_idx = max(0, peakIdx - 3)
        end_idx = min(len(t_arr)-1, peakIdx + 3)
        # 找dr/dt=0（径向速度零点），从负变正为近心点
        t_zero = safe_brentq(
            lambda tq: float(dr_dt_interp(tq)),
            t_arr[start_idx], t_arr[end_idx],
            t_min_data, t_max_data
        )
        if t_zero is not None:
            t_jing_period[k] = t_zero
        else:
            t_jing_period[k] = t_arr[peakIdx]

    # ========== 11. 近心点误差统计 ==========
    num_peri = len(t_jing_period)
    wuca_jing_all = np.zeros(num_peri)
    for k in range(num_peri):
        r_p_k = float(r_interp(t_jing_period[k]))
        wuca_jing_all[k] = abs(r_p_k - r_min_exact) / r_min_exact * 100

    if num_peri > 0:
        wuca_jing_first = wuca_jing_all[0]
        wuca_jing_max = np.max(wuca_jing_all)
        wuca_jing_final = wuca_jing_all[-1]
        wuca_jing_mean = np.mean(wuca_jing_all)
    else:
        wuca_jing_first = wuca_jing_max = wuca_jing_final = wuca_jing_mean = np.nan

    # ========== 12. 远心点检测+fallback ==========
    is_max_arr = islocalmax(r_smooth, min_sep=min_dist_time)
    locs_yuan = np.where(is_max_arr)[0]

    r_yuan_exact = np.nan
    wuca_yuan = 0.0

    if len(locs_yuan) > 0:
        apo_peakIdx = locs_yuan[locs_yuan > 0]
        apo_peakIdx = apo_peakIdx[0] if len(apo_peakIdx) > 0 else locs_yuan[0]
        start_apo = max(0, apo_peakIdx - 3)
        end_apo = min(len(t_arr)-1, apo_peakIdx + 3)
        t_apo_zero = safe_brentq(
            lambda tq: float(dr_dt_interp(tq)),
            t_arr[start_apo], t_arr[end_apo],
            t_min_data, t_max_data
        )
        if t_apo_zero is not None:
            t_apo_exact = t_apo_zero
        else:
            t_apo_exact = t_arr[apo_peakIdx]
        r_yuan_exact = float(r_interp(t_apo_exact))
        wuca_yuan = abs(r_yuan_exact - r_max_exact) / r_max_exact * 100

        if (not np.isfinite(r_yuan_exact)) or (r_yuan_exact < 0.5 * r_max_exact):
            print(f"[WARN] e={e_val}: apo root fallback triggered, "
                  f"r_yuan_exact={r_yuan_exact:.6f}, r_max_exact={r_max_exact:.6f}")

    # 近远心误差比值
    if wuca_yuan > 1e-6 and not np.isnan(wuca_jing_first) and wuca_jing_first > 1e-6:
        bizhi_jing_yuan = wuca_jing_first / wuca_yuan
    else:
        bizhi_jing_yuan = 0.0

    # ========== 13. 周期误差 ==========
    if num_peri >= 3:
        T_tuo_array = np.diff(t_jing_period)
        T_mean = np.median(T_tuo_array)
        T_std = np.std(T_tuo_array)
        T_tuo_array = T_tuo_array[np.abs(T_tuo_array - T_mean) <= 3 * T_std]
        T_tuo = np.mean(T_tuo_array) if len(T_tuo_array) > 0 else np.mean(np.diff(t_jing_period))
    elif num_peri == 2:
        T_tuo = t_jing_period[1] - t_jing_period[0]
    else:
        T_tuo = np.nan
    wuca_zhouqi = abs(T_tuo - T) / T * 100

    # ========== 14. 机械能误差 ==========
    v2 = vx1**2 + vy1**2 + vz1**2
    E_newton = 0.5 * v2 - GM_sgrA / r_all
    delta_1PN = (1 / c2_AU_year) * (
        (3/8) * v2**2
        + (3/2) * (GM_sgrA / r_all) * v2
        + 0.5 * (GM_sgrA / r_all)**2
    )
    E_1PN = E_newton + delta_1PN
    E_chu = E_1PN[0]
    wuca_E = abs(np.max(E_1PN) - np.min(E_1PN)) / abs(E_chu) * 100
    pianyi_E = abs(E_1PN[-1] - E_chu) / abs(E_chu) * 100

    # ========== 15. 角动量误差 ==========
    Lx = y * vz1 - z * vy1
    Ly = z * vx1 - x * vz1
    Lz = x * vy1 - y * vx1
    L_N = np.sqrt(Lx**2 + Ly**2 + Lz**2)
    corr_factor = 1 + (1 / c2_AU_year) * (v2 / 2 + 3 * GM_sgrA / r_all)
    J_1PN = L_N * corr_factor
    J_chu = J_1PN[0]
    wuca_J = abs(np.max(J_1PN) - np.min(J_1PN)) / J_chu * 100
    pianyi_J = abs(J_1PN[-1] - J_chu) / J_chu * 100

    # 角动量方向偏移
    L_chu_vec = np.array([Lx[0], Ly[0], Lz[0]])
    L_end_vec = np.array([Lx[-1], Ly[-1], Lz[-1]])
    cos_theta = np.dot(L_chu_vec, L_end_vec) / (np.linalg.norm(L_chu_vec) * np.linalg.norm(L_end_vec))
    cos_theta = clamp(cos_theta, -1 + 1e-12, 1 - 1e-12)
    L_jiaodong_deg = np.rad2deg(np.arccos(cos_theta))

    # ========== 16. 近心点进动角误差 ==========
    if len(t_jing_period) >= 3:
        omega_jing_exact = np.zeros(len(t_jing_period))
        for k in range(len(t_jing_period)):
            t_peri = t_jing_period[k]
            x_peri = x_interp(t_peri)
            y_peri = y_interp(t_peri)
            z_peri = z_interp(t_peri)
            vx_peri = vx_interp(t_peri)
            vy_peri = vy_interp(t_peri)
            vz_peri = vz_interp(t_peri)
            st_peri = np.array([x_peri, y_peri, z_peri, vx_peri, vy_peri, vz_peri])
            _, _, _, _, omega_rad, _ = kepler_elements(st_peri, GM_sgrA)
            omega_jing_exact[k] = np.rad2deg(omega_rad) if not np.isnan(omega_rad) else 0.0

        # 解缠绕
        omega_unwrap = np.zeros_like(omega_jing_exact)
        omega_unwrap[0] = omega_jing_exact[0]
        for k in range(1, len(omega_jing_exact)):
            delta = omega_jing_exact[k] - omega_unwrap[k-1]
            if delta > 180:
                omega_unwrap[k] = omega_jing_exact[k] - 360
            elif delta < -180:
                omega_unwrap[k] = omega_jing_exact[k] + 360
            else:
                omega_unwrap[k] = omega_jing_exact[k]
            if omega_unwrap[k] < omega_unwrap[k-1]:
                omega_unwrap[k] += 360

        valid_idx = np.arange(1, len(omega_unwrap))
        t_valid = t_jing_period[valid_idx]
        omega_valid = omega_unwrap[valid_idx]
        p = np.polyfit(t_valid, omega_valid, 1)
        omega_dot = p[0]
        N_real = len(t_valid) - 1
        T_real = (t_valid[-1] - t_valid[0]) / N_real
        L_jingdong = abs(omega_dot * T_real * n_orbits)

        delta_phi_rad = 6 * np.pi * GM_sgrA**2 / (c2_AU_year * (np.sqrt(GM_sgrA * a_AU * (1-e_val**2)))**2)
        L_jingdong_lilun = np.rad2deg(delta_phi_rad) * n_orbits
        wuca_jingdong = abs(L_jingdong - L_jingdong_lilun) / L_jingdong_lilun * 100
    else:
        wuca_jingdong = np.nan
        L_jingdong = np.nan
        L_jingdong_lilun = np.nan

    # 高偏心率自检
    if e_val >= 0.95:
        if len(t_jing_period) > 0:
            print(f"[check] e={e_val:.3f}, t_peri_first={t_jing_period[0]:.8f}, "
                  f"r_peri={wuca_jing_first:.3e}%")

    # ========== 17. 收敛节点数据【对齐MATLAB：步数为内部步索引】 ==========
    node_prec = np.full(len(T_nodes), np.nan)
    node_step = np.full(len(T_nodes), np.nan)
    node_energy = np.full(len(T_nodes), np.nan)
    if abs(e_val - 0.884649) < 1e-4 and T_nodes is not None:
        for n in range(len(T_nodes)):
            T_target = T_nodes[n] * T
            idx_target = np.where(t_arr <= T_target)[0]
            if len(idx_target) > 0:
                idx_target = idx_target[-1]
                node_step[n] = idx_target
            else:
                continue

            E_node = E_1PN[:idx_target+1]
            node_energy[n] = abs(np.max(E_node) - np.min(E_node)) / abs(E_node[0]) * 100

            if len(t_jing_period) >= 2:
                idx_jing_target = np.where(t_jing_period <= T_target)[0]
                if len(idx_jing_target) >= 2:
                    idx_jing_target = idx_jing_target[-1]
                    t_local = t_jing_period[:idx_jing_target+1]
                    omega_local = omega_unwrap[:idx_jing_target+1]

                    omega_local_unwrap = np.zeros_like(omega_local)
                    omega_local_unwrap[0] = omega_local[0]
                    for k in range(1, len(omega_local)):
                        delta = omega_local[k] - omega_local_unwrap[k-1]
                        if delta > 180:
                            omega_local_unwrap[k] = omega_local[k] - 360
                        elif delta < -180:
                            omega_local_unwrap[k] = omega_local[k] + 360
                        else:
                            omega_local_unwrap[k] = omega_local[k]
                        if omega_local_unwrap[k] < omega_local_unwrap[k-1]:
                            omega_local_unwrap[k] += 360

                    if len(t_local) >= 3:
                        t_loc_valid = t_local[1:]
                        omega_loc_valid = omega_local_unwrap[1:]
                        N_loc = len(t_loc_valid) - 1
                        T_loc_real = (t_loc_valid[-1] - t_loc_valid[0]) / N_loc
                        p_loc = np.polyfit(t_loc_valid, omega_loc_valid, 1)
                        prec_node = abs(p_loc[0] * T_loc_real * T_nodes[n])
                        prec_theory_node = np.rad2deg(6 * np.pi * GM_sgrA / (c2_AU_year * a_AU * (1 - e_val**2))) * T_nodes[n]
                        if prec_theory_node > 1e-6:
                            node_prec[n] = abs(prec_node - prec_theory_node) / prec_theory_node * 100

    # ========== 18. 组装输出（完全对齐MATLAB字段） ==========
    result = {}
    result['e_val'] = e_val
    result['r_min'] = r_min_exact
    result['r_max'] = r_max_exact
    result['res_E'] = res_E
    result['res_J'] = res_J
    result['wuca_yuan'] = wuca_yuan
    result['wuca_jing_first'] = wuca_jing_first
    result['wuca_jing_max'] = wuca_jing_max
    result['wuca_jing_final'] = wuca_jing_final
    result['wuca_jing_mean'] = wuca_jing_mean
    result['bizhi_jing_yuan'] = bizhi_jing_yuan
    result['T_tuo'] = T_tuo
    result['wuca_zhouqi'] = wuca_zhouqi
    result['wuca_E'] = wuca_E
    result['pianyi_E'] = pianyi_E
    result['wuca_J'] = wuca_J
    result['pianyi_J'] = pianyi_J
    result['L_jiaodong_deg'] = L_jiaodong_deg
    result['L_jingdong'] = L_jingdong
    result['L_jingdong_lilun'] = L_jingdong_lilun
    result['wuca_jingdong'] = wuca_jingdong
    result['time_cost'] = time_cost
    result['step_num'] = total_steps
    result['reject_count'] = np.nan
    result['total_attempts'] = total_steps
    result['reject_rate'] = np.nan
    result['conv_steps'] = node_step
    result['conv_prec_err'] = node_prec
    result['conv_energy_err'] = node_energy
    return result

# ==================================================
# 主循环：批量计算
# ==================================================
if __name__ == "__main__":
    e_array = [0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.884649, 0.9, 0.93, 0.95, 0.97]
    num_e = len(e_array)
    T_nodes = [1, 10, 50, 100, 500, 1000]

    params = {}
    params['GM_sgrA'] = GM_sgrA
    params['c_AU_year'] = c_AU_year
    params['c2_AU_year'] = c2_AU_year
    params['a_AU'] = 1031.0
    params['opts'] = {
        'RelTol': 1e-6,
        'AbsTol_r': 1e-9,
        'AbsTol_v': 1e-12,
        'MaxStep': 0.0
    }
    params['T_nodes'] = T_nodes
    params['R_total'] = R_total
    params['sample_rate'] = 5

    n_orbits_total = 1000

    wuca_yuan_array = np.zeros(num_e)
    wuca_jing_first_array = np.zeros(num_e)
    wuca_jing_max_array = np.zeros(num_e)
    wuca_jing_final_array = np.zeros(num_e)
    wuca_jing_mean_array = np.zeros(num_e)
    wuca_zhouqi_array = np.zeros(num_e)
    wuca_E_array = np.zeros(num_e)
    wuca_J_array = np.zeros(num_e)
    pianyi_E_array = np.zeros(num_e)
    pianyi_J_array = np.zeros(num_e)
    L_jiaodong_deg_array = np.zeros(num_e)
    wuca_jingdong_array = np.full(num_e, np.nan)
    time_cost_e = np.zeros(num_e)
    step_num_e = np.zeros(num_e)

    conv_steps = []
    conv_prec_err = []
    conv_energy_err = []

    print("=" * 100)
    print("IAS15 积分器 多偏心率 S2 星 1000T 批量计算【Hermite后处理 + 安全求根，严格对齐MATLAB】")
    print("=" * 100)

    for idx in range(num_e):
        e_val = e_array[idx]

        if e_val == 0:
            wuca_yuan_array[idx] = 0
            wuca_jing_first_array[idx] = 0
            wuca_zhouqi_array[idx] = 0
            wuca_E_array[idx] = 0
            wuca_J_array[idx] = 0
            print(f"偏心率e={e_val:.1f} 圆轨道，误差置0")
            print("-" * 100)
            continue

        res = run_ias15_single_e(e_val, params, n_orbits_total)

        wuca_yuan_array[idx] = res['wuca_yuan']
        wuca_jing_first_array[idx] = res['wuca_jing_first']
        wuca_jing_max_array[idx] = res['wuca_jing_max']
        wuca_jing_final_array[idx] = res['wuca_jing_final']
        wuca_jing_mean_array[idx] = res['wuca_jing_mean']
        wuca_zhouqi_array[idx] = res['wuca_zhouqi']
        wuca_E_array[idx] = res['wuca_E']
        wuca_J_array[idx] = res['wuca_J']
        pianyi_E_array[idx] = res['pianyi_E']
        pianyi_J_array[idx] = res['pianyi_J']
        L_jiaodong_deg_array[idx] = res['L_jiaodong_deg']
        wuca_jingdong_array[idx] = res['wuca_jingdong']
        step_num_e[idx] = res['step_num']
        time_cost_e[idx] = res['time_cost']

        if abs(e_val - 0.884649) < 1e-4:
            conv_steps = res['conv_steps']
            conv_prec_err = res['conv_prec_err']
            conv_energy_err = res['conv_energy_err']

        print(f"偏心率e={e_val:.6f}")
        print(f"[初值残差] 能量残差={res['res_E']:.4e}, 角动量残差={res['res_J']:.4e}")
        print(f"远心点={res['r_max']:.6f}AU, 近心点={res['r_min']:.6f}AU")
        print(f"远心点相对误差={res['wuca_yuan']:.6f}%, 首圈单步近心点误差={res['wuca_jing_first']:.15f}%, "
              f"全程最大近心点误差={res['wuca_jing_max']:.10f}%, 最终圈近心点误差={res['wuca_jing_final']:.10f}%, "
              f"全程平均近心点误差={res['wuca_jing_mean']:.10f}%, 近与远误差比值={res['bizhi_jing_yuan']:.6f}")
        print(f"周期={res['T_tuo']:.6f}, 周期相对误差={res['wuca_zhouqi']:.6f}%, "
              f"机械能相对误差={res['wuca_E']:.6f}%, 角动量误差={res['wuca_J']:.6f}%")
        print(f"机械能偏移={res['pianyi_E']:.6f}%, 角动量偏移={res['pianyi_J']:.6f}%, "
              f"角动量方向偏移角度={res['L_jiaodong_deg']:.6f}度")
        print(f"近心点进动角={res['L_jingdong']:.6f}度, 理论值={res['L_jingdong_lilun']:.6f}度, "
              f"近心点1000周期进动角相对误差={res['wuca_jingdong']:.6f}%, "
              f"计算耗时={res['time_cost']:.6f}s, 积分步数={int(res['step_num'])}")
        print("-" * 100)

    print("\n" + "=" * 100)
    print("===== S2星（e=0.884649）收敛图核心数据（IAS15） =====")
    print(f"{'周期节点':<8}{'累计积分步数':<16}{'近心点进动角相对误差(%)':<24}{'机械能相对误差(%)':<20}")
    print("-" * 80)
    for n in range(len(T_nodes)):
        if len(conv_steps) > n:
            print(f"{T_nodes[n]}T{'':<4}{conv_steps[n]:<16.0f}{conv_prec_err[n]:<24.6f}{conv_energy_err[n]:<20.6f}")
    print("=" * 100)
