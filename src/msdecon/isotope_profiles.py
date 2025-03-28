"""
This module will be used to hold the calculated theoretical isotopic profiles. 
Since the profiles of peptides with very similar masses are very similar, we don't need to exhaustively 
calculate the profiles for each peptide/mass, rather we can calculate the profile for a set of
theoretical masses and then match them to peptides of similar mass.

use peptacular:

estimate_isotopic_distribution(neutral_mass: float, max_isotopes: int | None = None, min_abundance_threshold: float | None = None, distribution_resolution: int | None = 5, use_neutron_count: bool = False, conv_min_abundance_threshold: float | None = None)→ List[Tuple[float, float]][source]
Predict the isotopic distribution of a molecule using the averagine model.

Parameters
:
neutral_mass (float) – The total neutral mass of the molecule.

max_isotopes (int) – The maximum number of isotopes to keep. If None, no limit is applied.

min_abundance_threshold (float) – The minimum abundance of an isotope to keep. If None, no threshold is applied.

distribution_resolution (int) – The resolution of the distribution. If None, no rounding is applied.

use_neutron_count (bool) – Whether to use neutron offsets instead of masses.

conv_min_abundance_threshold – The minimum abundance of an isotope to keep during convolution. If None,
no threshold is applied. :type conv_min_abundance_threshold: float

Returns
:
A list of tuples with (mass, abundance) representing the predicted isotopic distribution.

Return type
:
List[Tuple[float, float]]

# Example usage
>>> estimate_isotopic_distribution(800, 3, 0.0, 5)
[(800.00000976704, 1.0), (801.0033597670399, 0.37855049024562815), (802.00671976704, 0.06960308720881404)]

# Example usage
>>> estimate_isotopic_distribution(800, 3, 0.0, 5, True)
[(0, 1.0), (1, 0.4259356588479996), (2, 0.10915197919655152)]
"""

from dataclasses import dataclass
from typing import List, Tuple, Dict, Optional
import peptacular as pt
import math

from .data_structures import DeconvolutedPeak, Peak
from .constants import C13_NEUTRON_MASS

@dataclass
class IsotopeProfile:
    """
    A class that represents an isotopic profile for a given mass.
    Contains the normalized distribution of isotopes.
    """
    neutral_mass: float
    distribution: List[Tuple[float, float]]  # (mass, relative abundance)
    
    def get_mz_distribution(self, charge: int, neutral_mass: Optional[float] = None, neutron_mass: float = C13_NEUTRON_MASS) -> List[Tuple[float, float]]:
        """
        Converts the neutral mass distribution to an m/z distribution for a given charge.
        
        Args:
            charge: The charge state to convert to
            
        Returns:
            List of (m/z, relative abundance) tuples
        """

        if charge <= 0:
            raise ValueError("Charge must be a positive integer.")
        if not self.distribution:
            raise ValueError("Distribution is empty. Cannot compute m/z distribution.")
        
        if neutral_mass is None:
            neutral_mass = self.neutral_mass
        
        #todo: fix neutron mass
        return [((neutral_mass + n*neutron_mass)/charge + pt.PROTON_MASS, abundance) for n, abundance in self.distribution]

    @property
    def abundance(self) -> List[float]:
        """
        Returns the total abundance of the isotopic profile.
        """
        return [abundance for _, abundance in self.distribution]



class IsotopeProfileCache:
    """
    A cache of isotope profiles for different masses.
    Provides binned access to profiles with similar masses.
    """
    def __init__(self, 
                 bin_size: float = 10.0,
                 max_isotopes: int = 10):
        """
        Initialize an isotope profile cache.
        
        Args:
            bin_size: The size of mass bins for caching
            max_isotopes: Maximum number of isotopes to keep in each profile
            min_abundance_threshold: Minimum abundance threshold for isotopes
            distribution_resolution: Resolution of the isotope distribution
        """
        self.bin_size = bin_size
        self.max_isotopes = max_isotopes
        self.cache: Dict[int, IsotopeProfile] = {}
    
    def _get_bin_key(self, neutral_mass: float) -> int:
        """Get the bin key for a given mass."""
        return math.floor(neutral_mass / self.bin_size)
    
    def get_profile(self, neutral_mass: float) -> IsotopeProfile:
        """
        Get an isotope profile for a given mass.
        Uses cached values when available.
        
        Args:
            neutral_mass: The neutral mass to get the profile for
            
        Returns:
            An IsotopeProfile object
        """
        bin_key = self._get_bin_key(neutral_mass)
        
        if bin_key not in self.cache:
            # Calculate the center mass for this bin
            center_mass = bin_key * self.bin_size + (self.bin_size / 2)
            
            # Generate the profile using peptacular
            distribution = pt.estimate_isotopic_distribution(
                neutral_mass=center_mass,
                max_isotopes=self.max_isotopes,
                use_neutron_count=True
            )
            
            # Create and cache the profile
            self.cache[bin_key] = IsotopeProfile(
                neutral_mass=center_mass,
                distribution=distribution
            )
            
        return self.cache[bin_key]


# Create a default global cache instance
BIN_SIZE = 25
MAX_ISOTOPES = 5
default_profile_cache = IsotopeProfileCache(bin_size=BIN_SIZE, max_isotopes=MAX_ISOTOPES)

# populate with 0-10_000
for i in range(0, 10_000, BIN_SIZE):
    default_profile_cache.get_profile(i)


def get_theoretical_isotope_profile(
    neutral_mass: float, 
    charge: int, 
    cache: IsotopeProfileCache = default_profile_cache,
    neutron_mass: float = C13_NEUTRON_MASS
) -> DeconvolutedPeak:
    """
    Get a theoretical isotope profile for a given mass and charge.
    
    Args:
        neutral_mass: The neutral mass to get the profile for
        charge: The charge state
        cache: The cache to use (defaults to global instance)
        
    Returns:
        List of (m/z, relative abundance) tuples
    """
    profile = cache.get_profile(neutral_mass)
    dpeak = DeconvolutedPeak(
        peaks=[Peak((neutral_mass + neutron_mass)/charge + pt.PROTON_MASS, abundance) for neutron_count, abundance in profile.distribution],
        charge=charge,
        isotope_mass=neutron_mass,
        charge_carrier=pt.PROTON_MASS
    )
    
    return dpeak

import numpy as np
from scipy.stats import pearsonr
from typing import Union

def score_profiles(
    profile: "DeconvolutedPeak", 
    observed: "DeconvolutedPeak", 
    min_intensity: float = 0.0
) -> float:
    """
    Score the isotopic profile against observed data using multiple similarity metrics.

    Args:
        profile: The theoretical isotopic profile as DeconvolutedPeak object
        observed: The observed isotopic profile as DeconvolutedPeak object
        min_intensity: Minimum detection threshold (set intensities below this to zero)

    Returns:
        A combined score representing the fit of the profile to the observed data
    """
    # Extract intensities
    profile_intensities = np.array(profile.normalized_intensities)
    observed_intensities = np.array(observed.normalized_intensities)

    # Apply detection limit: zero out peaks below min_intensity
    profile_intensities[profile_intensities * np.max(observed.intensities) < min_intensity] = 0
    observed_intensities[observed_intensities * np.max(observed.intensities) < min_intensity] = 0

    # Pad with zeros to match lengths
    max_len = max(len(profile_intensities), len(observed_intensities))
    profile_intensities = np.pad(profile_intensities, (0, max_len - len(profile_intensities)))
    observed_intensities = np.pad(observed_intensities, (0, max_len - len(observed_intensities)))

    if np.sum(observed_intensities) == 0 or np.sum(profile_intensities) == 0:
        raise ValueError("Profiles must have non-zero total abundance.")

    # Normalize both profiles
    normalized_profile = profile_intensities / np.sum(profile_intensities)
    normalized_observed = observed_intensities / np.sum(observed_intensities)

    # Cosine similarity
    cosine_sim = np.dot(normalized_profile, normalized_observed) / (
        np.linalg.norm(normalized_profile) * np.linalg.norm(normalized_observed)
    )

    # Pearson correlation
    pearson_corr, _ = pearsonr(normalized_profile, normalized_observed)

    # RMSE
    rmse = np.sqrt(np.mean((normalized_profile - normalized_observed) ** 2))
    
    # Combine metrics into a weighted score
    score = (0.4 * cosine_sim) + (0.4 * pearson_corr) + (0.2 * (1 - rmse))

    return score


@dataclass
class ScoreResult:
    theo_dpeak: DeconvolutedPeak
    observed_dpeak: DeconvolutedPeak
    min_intensity: float = 0.0

    @property
    def score(self) -> float:
        """
        Returns the score of the isotopic profile comparison.
        """
        return score_profiles(
            profile=self.theo_dpeak,
            observed=self.observed_dpeak,
            min_intensity=self.min_intensity
        )

    @property
    def compare_str(self) -> str:
        """
        Returns a formatted string representation of the score result,
        showing both normalized and non-normalized values with LOD filtering.
        Theo (Raw) is normalized to the max observed value.
        """
        min_intensity = self.min_intensity  # LOD threshold

        # Extract values
        theo_raw = np.array(self.theo_dpeak.intensities)
        obs_raw = np.array(self.observed_dpeak.intensities)
        theo_norm = np.array(self.theo_dpeak.normalized_intensities)
        obs_norm = np.array(self.observed_dpeak.normalized_intensities)

        # Normalize Theo (Raw) to the max observed value
        max_obs = np.max(obs_raw) if len(obs_raw) > 0 else 1.0
        theo_raw_norm = theo_raw * max_obs

        # Ensure consistent length by padding with NaN
        max_len = max(len(theo_raw_norm), len(obs_raw))
        
        theo_raw_norm = np.pad(theo_raw_norm, (0, max_len - len(theo_raw_norm)), constant_values=0)
        obs_raw = np.pad(obs_raw, (0, max_len - len(obs_raw)), constant_values=0)
        
        theo_norm = np.pad(theo_norm, (0, max_len - len(theo_norm)), constant_values=0)
        obs_norm = np.pad(obs_norm, (0, max_len - len(obs_norm)), constant_values=0)


        # Apply LOD filtering: Set values below LOD to NaN
        #theo_norm[theo_norm * max_obs < min_intensity] = np.nan
        #obs_norm[obs_norm * max_obs < min_intensity] = np.nan
        #theo_raw_norm[theo_raw_norm < min_intensity] = np.nan
        #obs_raw[obs_raw < min_intensity] = np.nan

        # Format values into strings with 'None' for NaN
        def format_value(x: float) -> str:
            return f"{x:.4f}" if not np.isnan(x) else "None"

        theo_raw_str = [format_value(x) for x in theo_raw_norm]
        obs_raw_str = [format_value(x) for x in obs_raw]
        theo_norm_str = [format_value(x) for x in theo_norm]
        obs_norm_str = [format_value(x) for x in obs_norm]

        # Create the comparison string with Theo and Obs side by side
        header = "Theo (Raw)    Obs (Raw)         |   Theo (Norm)       Obs (Norm)"
        comparison = "\n".join(
            f"{t_raw:<18} {o_raw:<18} |   {t_norm:<18} {o_norm:<18}"
            for t_raw, o_raw, t_norm, o_norm in zip(theo_raw_str, obs_raw_str, theo_norm_str, obs_norm_str)
        )

        return f"Score: {self.score:.4f}\n{header}\n{comparison}"




def score_isotope_profile(
    dpeak: DeconvolutedPeak,
    min_intensity: float = 0.0,
) -> ScoreResult:
    """
    Score the isotopic profile against observed data.
    
    Args:
        profile: The observed isotopic profile
        neutral_mass: The neutral mass of the theoretical profile
        charge: The charge state of the theoretical profile
        
    Returns:
        A score representing the fit of the profile to the observed data
    """
    # Get the theoretical isotope profile
    theoretical_profile = get_theoretical_isotope_profile(neutral_mass=dpeak.base_peak_neutral_mass, 
                                                          charge=dpeak.charge)
    
    return ScoreResult(
        theo_dpeak=theoretical_profile,
        observed_dpeak=dpeak,
        min_intensity=min_intensity
    )
