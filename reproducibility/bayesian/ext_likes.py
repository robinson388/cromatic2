"""External likelihood helpers for Cobaya smoke tests and Phase D hooks."""


def logp_H0_gaussian(_self=None, H0=67.4):
    return -0.5 * ((H0 - 67.4) / 0.5) ** 2


def logp_beta_struct_pull(_self=None, beta_struct=1.74):
    return -0.5 * ((beta_struct - 1.74) / 0.4) ** 2


def logp_channel_bundle(
    _self=None, H0=67.4, beta_struct=1.74, beta_global=0.08, B_max=0.0767
):
    """Joint smoke likelihood so Cobaya sees all channel params as used."""
    lp = logp_H0_gaussian(_self, H0)
    lp += logp_beta_struct_pull(_self, beta_struct)
    lp += -0.5 * ((beta_global - 0.08) / 0.05) ** 2
    lp += -0.5 * ((B_max - 0.0767) / 0.02) ** 2
    return lp


def logp_shoes_H0_eff(_self=None, H0=67.4, beta_struct=1.74, B_max=0.0767):
    """
    SH0ES-like Gaussian on the effective local H0 reading at Cepheid I.
    H0_local = H0_star * (1 + beta_struct * B_max * G_I),
    G_I = 1 - exp(-800/814).
    Central: 73.04 ± 1.04 (Riess+2022 scale).
    """
    import math

    g_I = 1.0 - math.exp(-800.0 / 814.0)
    h_loc = H0 * (1.0 + beta_struct * B_max * g_I)
    return -0.5 * ((h_loc - 73.04) / 1.04) ** 2


def dH0_roman(beta_struct, B_max, H0):
    """Derived ΔH0 Roman F062→F158 at frozen λ0=814 nm."""
    import math

    g158 = 1.0 - math.exp(-1580.0 / 814.0)
    g062 = 1.0 - math.exp(-620.0 / 814.0)
    return H0 * beta_struct * B_max * (g158 - g062)
