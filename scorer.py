from msdecon.isotope_profiles import get_theoretical_isotope_profile, score_isotope_profile
from msdecon.data_structures import DeconvolutedPeak, Peak
from src.msdecon.deconvolution import deconvolute


# laod default_spectra.txt
spectra = open('default_spectra.txt', 'r').read()
lines = [line.strip() for line in spectra.split('\n') if line.strip()]
mz_array = [float(line.split()[0]) for line in lines]
intensity_array = [float(line.split()[1]) for line in lines]
peaks = [(mz, intensity) for mz, intensity in zip(mz_array, intensity_array)]

dpeaks = deconvolute(
    peaks,
    tolerance=50,
    tolerance_type='ppm',
    charge_range=(1, 3),
    max_left_decrease=0.6,
    max_right_decrease=0.9,
    isotope_mass=1.0033548378,
    charge_carrier=1.007276466812
)


for dpeak in dpeaks[:100]:
    if dpeak.charge is not None:
        #print(f"Deconvoluted Peak: {dpeak.peaks}, Charge: {dpeak.charge}, Intensity: {dpeak.total_intensity}")
        score = score_isotope_profile(dpeak, 50)
        print(score.compare_str)
        