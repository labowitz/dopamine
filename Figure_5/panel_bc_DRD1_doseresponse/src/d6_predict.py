"""
d6_predict.py — minimal prediction helpers for Phase D6 model.

Contains only what's needed to RENDER the figure from cached data:
- per-condition qPCR retentions (QPCR_RETAIN)
- F_i computation (fractions_qpcr)
- model prediction (predict_drd1_d6)
- locked sensor parameters (Y_MAX_LOCKED, N_SENS_LOCKED)

Does NOT include the fit machinery (which needs DataGated_npy).
For refitting, use src/phase_d6_threshold_sensor.py from the main project tree.
"""
import numpy as np
from combo_model import receptor_occupancy

# ───────────────────────────────────────────────────────────────────
# qPCR-derived per-condition AC retention (Run 7, mean fold change vs WT)
# ───────────────────────────────────────────────────────────────────
F6_WT = 0.656   # WT AC6 fraction of total endogenous AC mRNA
F7_WT = 0.113   # WT AC7
F9_WT = 0.231   # WT AC9

# (AC6, AC7, AC9) retention per condition. 1.00 = intact / WT level.
QPCR_RETAIN = {
    'WT (siNT)':                   (1.00, 1.00, 1.00),
    'AC6 only (siAC7+9)':          (1.00, 0.50, 0.29),
    'AC7 only (siAC6+9)':          (0.48, 1.00, 0.26),
    'AC9 only (siAC6+7)':          (0.43, 0.62, 1.00),
    'AC6+AC7 (siAC9)':             (1.00, 1.00, 0.32),
    'AC6+AC9 (siAC7)':             (1.00, 0.38, 1.00),
    'AC7+AC9 (siAC6)':             (0.30, 1.00, 1.00),
    'Triple KD (siAC6+7+9)':       (0.30, 0.38, 0.32),  # singles' values
}

# ───────────────────────────────────────────────────────────────────
# Sensor calibration (LOCKED from FSK titration)
# Source: data/sensor_camping1_FSK.json
# ───────────────────────────────────────────────────────────────────
N_SENS_LOCKED = 1.845
Y_MAX_LOCKED = 0.922

def fractions_qpcr(cond, gamma=1.0):
    """Effective F_i for condition. F_i = F_i_WT × (qPCR_retention)^γ.

    Returns (F6, F7, F9, pool).
    """
    r6, r7, r9 = QPCR_RETAIN[cond]
    F6 = F6_WT * (r6 ** gamma)
    F7 = F7_WT * (r7 ** gamma)
    F9 = F9_WT * (r9 ** gamma)
    return F6, F7, F9, F6 + F7 + F9

def predict_drd1_d6(DA, tau, F6, F7, F9, P, p_gs):
    """Phase D6 forward model.

    Cascade:
        ρ(DA)              = receptor occupancy (Hill, Kd & n_R locked from Fig 2c)
        D_Gs = τ · ρ       = drive (Gs in excess, no pool saturation)
        cAMP_i             = b_i + V_max,i · D_Gs^m_i / (D_Gs^m_i + Km_i^m_i)  per AC
        D_total            = b_0 + Σ F_i · cAMP_i
        y                  = y_max · D_total^n_sens / (D_total^n_sens + K_sens^n_sens)
                             with y_max, n_sens LOCKED from FSK calibration

    Args:
        DA   : dopamine concentration (M, scalar)
        tau  : PE-A bin centre (receptor surface expression)
        F6, F7, F9 : per-AC fractions for this condition
        P    : dict of fitted Phase D6 params (includes b_0, b_6/7/9,
               V_max,6/7/9, Km_6/7/9, m_6/7/9, gamma, K_sens)
        p_gs : dict of Fig 2c-locked Gs sub-pathway params (Kd, n, rho0, etc.)

    Returns: scalar predicted y (no contamination correction).
    """
    rho = float(receptor_occupancy(np.array([DA]),
                                   Kd=p_gs['Kd'],
                                   n=p_gs['n'],
                                   rho0=p_gs.get('rho0', 0.0)).item())
    D_gs = tau * rho

    def ac(b, Vmax, Km, m):
        if D_gs <= 0:
            return b
        return b + Vmax * (D_gs ** m) / (D_gs ** m + Km ** m)

    cAMP_6 = ac(P['b6'], P['Vmax6'], P['Km6'], P['m6'])
    cAMP_7 = ac(P['b7'], P['Vmax7'], P['Km7'], P['m7'])
    cAMP_9 = ac(P['b9'], P['Vmax9'], P['Km9'], P['m9'])
    D_total = P['b0'] + F6 * cAMP_6 + F7 * cAMP_7 + F9 * cAMP_9

    if D_total <= 0:
        return 0.0
    return Y_MAX_LOCKED * (D_total ** N_SENS_LOCKED) / (
        D_total ** N_SENS_LOCKED + P['K_sens'] ** N_SENS_LOCKED)
