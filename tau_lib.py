import numpy as np

T_CAP_YEARS = 30.0
T_CAP = T_CAP_YEARS * 365.0
TOL = 0.05
BIOMASS_THRESHOLD = 1.0

def time_to_equilibrium(t, B0, B1, tol=TOL, thresh=BIOMASS_THRESHOLD,
                        require_b1=True):
    t = np.asarray(t, dtype=float)
    B0 = np.maximum(np.asarray(B0, dtype=float), 0.0)
    B1 = np.maximum(np.asarray(B1, dtype=float), 0.0)
    if t.size < 3:
        return 0.0, False

    B0f, B1f = B0[-1], B1[-1]
    if not (np.isfinite(B0f) and np.isfinite(B1f)):
        return 0.0, False

    if B1f < thresh and (require_b1 or B0f < thresh):
        return 0.0, False

    s0 = max(B0.max(), 1e-12)
    s1 = max(B1.max(), 1e-12)
    dev = np.maximum(np.abs(B0 - B0f) / s0, np.abs(B1 - B1f) / s1)

    tail = t >= (t[-1] - 0.10 * (t[-1] - t[0]))
    if dev[tail].max() > tol:
        return float(t[-1]), True

    moving = np.where(dev > tol)[0]
    if moving.size == 0:
        return 0.0, False
    i = moving[-1]
    if i + 1 >= t.size:
        return float(t[-1]), True
    return float(t[i + 1]), False

def summarise(taus, censored, succeeded=None):
    taus = np.asarray(taus, dtype=float)
    if taus.size == 0:
        return 0.0, 0.0, 0.0
    succ = taus > 0 if succeeded is None else np.asarray(succeeded, dtype=bool)
    return (float(np.median(taus)),
            float(np.mean(censored)),
            float(np.mean(succ)))
