AVERAGINE_RATIOS = {
    'C': 4.9384,
    'H': 7.7583,
    'N': 1.3577,
    'O': 1.4773,
    'S': 0.0417
}

ISOTOPE_RATIOS = {
    'C': {0: 0.9893, 1: 0.0107},
    'H': {0: 0.999885, 1: 0.000115, 2: 0.0},
    'N': {0: 0.99632, 1: 0.00368},
    'O': {0: 0.99757, 1: 0.00038, 2: 0.00205},
    'S': {0: 0.9499, 1: 0.0075, 2: 0.0425, 4: 0.0001}
}

ISOTOPE_MASSES = {
    'C': {0: 12.0,         1: 13.0033548378},
    'H': {0: 1.00782503223, 1: 2.0141017778, 2: 3.0160293201},
    'N': {0: 14.00307400443, 1: 15.00010889888},
    'O': {0: 15.99491461957, 1: 16.99913170,    2: 17.99915961286},
    'S': {0: 31.9720707,     1: 32.97145876,    2: 33.9678669,  4: 35.96708071}
}


def compute_average_m1_mass_diff(
    comp: dict[str, int],
    isotope_abundances: dict[str, dict[int, float]],
    isotope_masses: dict[str, dict[int, float]]
):
    """
    Compute the average expected mass difference between M and M+1
    isotopic peaks for the given element composition.
    """
    total_prob = 0.0
    total_mass_shift = 0.0

    for element, count in comp.items():
        # Probability of having the M+1 isotope for this element
        p1 = isotope_abundances[element].get(1, 0.0)
        # Mass shift between isotope 0 and isotope 1
        m0 = isotope_masses[element].get(0, 0.0)
        m1 = isotope_masses[element].get(1, 0.0)
        delta = m1 - m0

        # Weighted contribution to M+1
        total_prob += count * p1
        total_mass_shift += count * p1 * delta

    return total_mass_shift / total_prob


if __name__ == "__main__":
    avg_diff = compute_average_m1_mass_diff(
        AVERAGINE_RATIOS,
        ISOTOPE_RATIOS,
        ISOTOPE_MASSES
    )
    print(f"Average M to M+1 mass difference = {avg_diff:.6f} Da")
