#this script generates the reflectance of a film based on a known thickness, 
#adds noise to simulate measured data, then approximates the film's thickness.

import numpy as np
import matplotlib.pyplot as plt
import math
from scipy.optimize import curve_fit

#constants
air_index = 1 #n value of vacuum/air
film_index = 1.46 #n value of SiO2
wafer_index = 3.9 #n value of Si
d_known = 700 #known thickness (nm)
lower_wavelength = 400
upper_wavelength = 900
points = 501

def delta(wavelength, thickness): #function to compute delta piece of phase angle.
    return (4 * math.pi * film_index * thickness)/wavelength

def fresnel(): #function to compute fresnel coefficients for reflectance calculation.
    fresnel_1 = (air_index - film_index) / (air_index + film_index)
    fresnel_2 = (film_index - wafer_index) / (film_index + wafer_index)
    return fresnel_1, fresnel_2

def reflectance(wavelength, thickness):
    fresnel_1, fresnel_2 = fresnel() #compute fresnel coefficients for air-to-film and film-to-wafer
    phasor = np.exp(1j * delta(wavelength, thickness)) #compute phase angle

    #compute reflectance amplitude fraction seperately
    ref_amp_num = fresnel_1 + fresnel_2 * phasor 
    ref_amp_denom = 1 + fresnel_1 * fresnel_2 * phasor

    reflected_amp = ref_amp_num/ref_amp_denom #combine into fraction
    return np.abs(reflected_amp) ** 2 #return power

def grid_search(): #find the least variance between the actual data and our spectra generated with d_candidates
    d_candidates = np.arange(50, 2000, 1) #list of potential flim thicknesses
    scores = []

    for d in d_candidates:
        predicted_spectrum = reflectance(wavelength, d) #reflection spectrum from potential film thickness
        chi_squared = np.sum(((reflectance_dirty - predicted_spectrum) / sigma) ** 2) #chi-square goodness-of-fit for variance
        scores.append(chi_squared)

    lowest_index = np.argmin(scores) #find lowest chi-squared
    return d_candidates[lowest_index]

wavelength =  np.linspace(lower_wavelength, upper_wavelength, points)
reflectance_clean = reflectance(wavelength, d_known) #compute reflectance from 400-900nm with film thickness d_known (above)

#as usual, generate some gaussian noise and add it to clean data
rng = np.random.default_rng(13127)
sigma = 0.005
noise = rng.normal(0, sigma, points)

reflectance_dirty = reflectance_clean + noise

#establish initial guess using grid search
d_guess = grid_search()

#fit curve using curve_fit()
best_fit, pcov = curve_fit(reflectance, wavelength, reflectance_dirty, d_guess, sigma, absolute_sigma=True)
d_bf = best_fit[0]
uncert = np.sqrt(pcov[0][0])
reflectance_fitted = reflectance(wavelength, d_bf)

#terminal summary
print(f"Fitted film thickness > {d_bf:.2f}")
print(f"Uncertainty > +/- {uncert:.2f}nm")

#make figure
fig, axs = plt.subplots(2, 1, sharex=True)

#labels
axs[0].set_title(f"Reflectance of a thin film. Fitted Thickness: {d_bf:.2f}nm +/- {uncert:.2f}nm")
axs[1].set_xlabel("Wavelength (nm)")
axs[0].set_ylabel("Reflectance")
axs[1].set_ylabel(r"$R_\mathrm{meas} - R_\mathrm{fit}$")

#plot graphs
axs[0].plot(wavelength, reflectance_dirty, 'o', markersize = 2, color = 'red', label = 'Reflectance, measured')
axs[1].plot(wavelength, reflectance_dirty - reflectance_fitted, 'o', markersize = 2, color = 'orange', label = 'Residuals')
axs[1].axhline(0, color='gray', linestyle='--', linewidth=1)
axs[0].plot(wavelength, reflectance_fitted, label = "Reflectance, fitted", zorder = 2, linewidth = 1)

#legends
axs[0].legend(loc = 'upper right', fontsize = '8')
axs[1].legend(loc = 'upper right', fontsize = '9')

#save and show
fig.savefig("film_thickness_analysis.png")
plt.show()



