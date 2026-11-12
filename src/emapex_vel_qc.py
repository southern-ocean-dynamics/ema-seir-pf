"""
Python port of the EM-APEX velocity QC manual (Cyriac et al. 2023, steps 6-9)
for the per-cast CSV files read by read_velocity().

Each cast is a pandas DataFrame with columns
    P, u1, v1, verr1, u2, v2, verr2, dpdt, timestamp   (timestamp = unix seconds)
so keep 'timestamp' as a column (do not drop it) when you use these functions.
`casts` below is a list of (header, df_descent, df_ascent), one per file/float.

Background (verified against elec2vels1.m): alpha only rotates the electrode
coefficient pair, so adding d to alpha rotates (u, v_without_W) by d exactly,
    u' =  u cos d + vwo sin d
    vwo' = -u sin d + vwo cos d ,        v = vwo + kappa*sfw*dpdt
where sfw = fh/fz*(1+c2)/(1+c1).  This is why the compass calibration can be
redone from the CSV values.  Only the sign/definition of the W term (kappa)
in the CSV is NOT determined by the data and must be confirmed 
(see estimate_dalpha: the sign of the result flips with kappa).
"""
import numpy as np

# header -----------------------------------------------------------------------------
def hdr_float(header, key, idx=0):
    """'[31.537]' -> 31.537"""
    return float(str(header[key][idx]).strip('[] '))


def sfw_factor(header, cast):
    """fh/fz*(1+c2)/(1+c1) as in elec2vels1.m. cast = 'Descent' or 'Ascent'."""
    fh, fz = hdr_float(header, f'{cast} fh'), hdr_float(header, f'{cast} fz')
    c1, c2 = hdr_float(header, 'Constant c1e1'), hdr_float(header, 'Constant c2e1')
    return fh / fz * (1 + c2) / (1 + c1)


def wterm(df, header, cast, kappa):
    """Part of v due to vertical float motion, v = vwo + wterm."""
    return kappa * sfw_factor(header, cast) * df['dpdt'].to_numpy(float)

# step 6: spike removal --------------------------------------------------------------
def delete_bad_vels(u, v, verr, p, max_bad=50):
    """Port of delete_bad_vels.m. Returns u, v, n_bad, whole_profile_rejected."""
    u, v = np.array(u, float), np.array(v, float)
    verr, p = np.asarray(verr, float), np.asarray(p, float)
    with np.errstate(invalid='ignore'):
        bad = ((np.abs(u) > 2) | (np.abs(v) > 2) |
               ((verr > .015) & (p > 100) & (p <= 220)) |
               ((verr > .008) & (p > 220) & (p <= 900)) |
               ((verr > .005) & (p > 900)))
    n = int(bad.sum())
    u[bad] = np.nan
    v[bad] = np.nan
    whole = n > max_bad
    if whole:
        u[:] = np.nan
        v[:] = np.nan
    return u, v, n, whole


def qc_cast(df, max_bad=50):
    """Apply delete_bad_vels to both channels of one cast (raw kept as *_raw)."""
    out, stats = df.copy(), {}
    for ch in (1, 2):
        out[f'u{ch}_raw'], out[f'v{ch}_raw'] = df[f'u{ch}'], df[f'v{ch}']
        u, v, n, whole = delete_bad_vels(df[f'u{ch}'], df[f'v{ch}'],
                                         df[f'verr{ch}'], df['P'], max_bad)
        out[f'u{ch}'], out[f'v{ch}'] = u, v
        stats[ch] = dict(n_bad=n, profile_rejected=whole)
    return out, stats

# step 7: compass angle calibration --------------------------------------------------
def rotate_uv(u, v, d, w=0.0):
    """Velocity after adding d (radians) to alpha. w = wterm array (v = vwo + w)."""
    vwo = v - w
    c, s = np.cos(d), np.sin(d)
    return u * c + vwo * s, -u * s + vwo * c + w


def bottom_window(dn, up, window_s=1800):
    """Boolean masks (down, up) for the bottom overlap, as in match_ud_bias_v2_ucomp.m.
    None if the casts are more than 30 min apart or do not overlap."""
    t_dn, p_dn = dn['timestamp'].to_numpy(float), dn['P'].to_numpy(float)
    t_up, p_up = up['timestamp'].to_numpy(float), up['P'].to_numpy(float)
    if abs(t_up[0] - t_dn[-1]) >= window_s:
        return None
    i_dn = np.where(t_dn[-1] - t_dn < window_s)[0]
    i_up = np.where(t_up - t_up[0] < window_s)[0]
    shallowest_bottom = np.nanmin([p_dn[-1], p_up[0]])
    deepest_top = np.nanmax([p_dn[i_dn[0]], p_up[i_up[-1]]])
    with np.errstate(invalid='ignore'):
        m_dn = (p_dn <= shallowest_bottom) & (p_dn >= deepest_top)
        m_up = (p_up <= shallowest_bottom) & (p_up >= deepest_top)
    return (m_dn, m_up) if (m_dn.any() and m_up.any()) else None


def bottom_mismatch(dn, up, ch, w_dn, w_up, d=0.0, window_s=1800):
    """After rotating by d: (du, dvwo, dv, mean_u_down) = down minus up, bottom window."""
    win = bottom_window(dn, up, window_s)
    if win is None:
        return None
    res = []
    for df, w, m in ((dn, w_dn, win[0]), (up, w_up, win[1])):
        u, v = rotate_uv(df[f'u{ch}'].to_numpy(float), df[f'v{ch}'].to_numpy(float), d, w)
        ok = m & np.isfinite(u) & np.isfinite(v)
        if not ok.any():
            return None
        res.append((u[ok].mean(), (v - w)[ok].mean(), v[ok].mean()))
    (ud, vwd, vd), (uu, vwu, vu) = res
    return ud - uu, vwd - vwu, vd - vu, ud


def pair_dalpha(dn, up, ch, w_dn, w_up, window_s=1800):
    """Closed-form equivalent of the 1-degree sweep in match_ud_bias_v2_ucomp.m.
    du(d) = du cos d + dvwo sin d = 0  ->  d = atan2(-du, dvwo), wrapped to (-90, 90]."""
    r = bottom_mismatch(dn, up, ch, w_dn, w_up, 0.0, window_s)
    if r is None:
        return None
    du, dvwo, _, u_dn = r
    d = np.arctan2(-du, dvwo)
    if d > np.pi / 2:
        d -= np.pi
    elif d <= -np.pi / 2:
        d += np.pi
    return d, du, dvwo, u_dn


def estimate_dalpha(casts, ch, kappa=1.0, method='mean', window_s=1800, max_abs_u=1.0):
    """Float-wide alpha increment (radians) for channel ch.
    method 'mean'   = what the MATLAB code did (da1_bar / da2_bar)
           'median' = robust version of the same
           'lsq'    = one angle minimising the pooled du^2 (no per-pair ratios)
    Returns (estimate, per_pair array [d, du, dvwo, u_down])."""
    rows = []
    for header, dn, up in casts:
        r = pair_dalpha(dn, up, ch, wterm(dn, header, 'Descent', kappa),
                        wterm(up, header, 'Ascent', kappa), window_s)
        if r is not None and abs(r[3]) < max_abs_u:
            rows.append(r)
    if not rows:
        return np.nan, np.empty((0, 4))
    arr = np.array(rows)
    if method == 'mean':
        est = arr[:, 0].mean()
    elif method == 'median':
        est = np.median(arr[:, 0])
    elif method == 'lsq':
        a, b = arr[:, 1], arr[:, 2]
        est = 0.5 * np.arctan2(-2 * (a * b).sum(), (b ** 2 - a ** 2).sum())
    else:
        raise ValueError(method)
    return est, arr


def apply_dalpha(df, header, cast, d1, d2, kappa=1.0):
    """Return a copy of a cast with channel 1 / 2 rotated by d1 / d2 (radians)."""
    out = df.copy()
    w = wterm(df, header, cast, kappa)
    for ch, d in ((1, d1), (2, d2)):
        out[f'u{ch}'], out[f'v{ch}'] = rotate_uv(df[f'u{ch}'].to_numpy(float),
                                                  df[f'v{ch}'].to_numpy(float), d, w)
    return out

# step 8: absolute velocity ---------------------------------------------------------- 
def to_geographic(u, v, magvar_deg):
    """Same as comp2speed(u,v,magvar) -> speed2comp(spd,dir,0): rotate clockwise by magvar."""
    m = np.deg2rad(magvar_deg)
    return u * np.cos(m) + v * np.sin(m), -u * np.sin(m) + v * np.cos(m)


def gps_velocity(lat1, lon1, t1, lat2, lon2, t2):
    """Mean eastward / northward speed between two fixes (m/s); same mean-latitude
    approximation as sw_dist."""
    R = 6371000.0
    dy = R * np.deg2rad(lat2 - lat1)
    dlon = ((lon2 - lon1 + 180.0) % 360.0) - 180.0
    dx = R * np.cos(np.deg2rad(0.5 * (lat1 + lat2))) * np.deg2rad(dlon)
    return dx / (t2 - t1), dy / (t2 - t1)


def _trapz(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))

def absolute_velocity(header, dn, up, start='Descent', end='Ascent', min_valid=100):
    """dn/up must already be alpha-corrected and spike-screened (apply_dalpha, qc_cast).
    Port of calc_vel_offset.m + merge_veloffset_floatstruct.m for one down/up pair.
    Returns dict with u_gps, v_gps and, per channel, offsets and u_abs/v_abs for both casts."""
    t1 = hdr_float(header, f'{start} GPS Timestamp')
    t2 = hdr_float(header, f'{end} GPS Timestamp')
    if dn['timestamp'].iloc[0] < t1 or up['timestamp'].iloc[-1] > t2:
        print('Warning: casts start before / end after the GPS fixes - check which fixes to use')
    u_gps, v_gps = gps_velocity(hdr_float(header, f'{start} GPS LAT'),
                                hdr_float(header, f'{start} GPS LON'), t1,
                                hdr_float(header, f'{end} GPS LAT'),
                                hdr_float(header, f'{end} GPS LON'), t2)
    out = dict(u_gps=u_gps, v_gps=v_gps)
    mv_dn, mv_up = hdr_float(header, 'Descent magvar'), hdr_float(header, 'Ascent magvar')
    for ch in (1, 2):
        ud, vd = to_geographic(dn[f'u{ch}'].to_numpy(float), dn[f'v{ch}'].to_numpy(float), mv_dn)
        uu, vu = to_geographic(up[f'u{ch}'].to_numpy(float), up[f'v{ch}'].to_numpy(float), mv_up)
        ok_d, ok_u = np.isfinite(ud * vd), np.isfinite(uu * vu)
        if ok_d.sum() <= min_valid or ok_u.sum() <= min_valid:
            out[ch] = None
            continue
        # velocity at the ends is extended to the surface (first/last value), as in the MATLAB code
        t = np.concatenate([[t1], dn['timestamp'], up['timestamp'], [t2]]).astype(float)
        U = np.concatenate([[ud[0]], ud, uu, [uu[-1]]])
        V = np.concatenate([[vd[0]], vd, vu, [vu[-1]]])
        ok = np.isfinite(U * V)
        mean_u = _trapz(U[ok], t[ok]) / (t2 - t1)
        mean_v = _trapz(V[ok], t[ok]) / (t2 - t1)
        off_u, off_v = u_gps - mean_u, v_gps - mean_v
        out[ch] = dict(offset_u=off_u, offset_v=off_v,
                       u_abs_dn=ud + off_u, v_abs_dn=vd + off_v,
                       u_abs_up=uu + off_u, v_abs_up=vu + off_v)
    return out
