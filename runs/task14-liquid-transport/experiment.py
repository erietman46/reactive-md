"""The measured saturated liquid N2O4 (Larrain and Bonilla, OSTI 4388791 (1974),
smoothed correlations, 261.9 to 294.3 K): the reference of the sweep."""


def density_g_cm3(t):
    """rho = 2.12231 - 0.0023077 T (mainly Mittasch, Kuss and Schlueter 1927)."""
    return 2.12231 - 0.0023077 * t


def viscosity_mPa_s(t):
    """mu = 28.155 (T - 132.26)^-1.7349 poise (Thorpe and Rodger 1894)."""
    return 28.155 * (t - 132.26) ** -1.7349 * 100.0


def conductivity_W_per_m_K(t):
    """k = 0.00146524 - 3.857e-6 T cal/(cm s K) (Navarro, Larrain and Bonilla 1970).
    Other handbooks give some 5-7% less at 293 K."""
    return (0.00146524 - 3.857e-6 * t) * 418.4
