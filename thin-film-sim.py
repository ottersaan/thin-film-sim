#this script generates the reflectance of a film based on a known thickness, 
#adds noise to simulate measured data, then approximates the film's thickness.

import numpy as np
import matplotlib.pyplot as plt
import math

#constants
air_index = 1 #n value of vacuum/air
film_index = 1.46 #n value of SiO2
wafer_index = 3.9 #n value of Si
d_known = 500 #known thickness (nm)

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

wavelength =  np.linspace(400, 900, 501)
reflectance_clean = reflectance(wavelength, d_known) #compute reflectance from 400-900nm with film thickness d_known (above)

#as usual, generate some gaussian noise and add it to clean data
rng = np.random.default_rng(13127)
sigma = 0.0005
noise = rng.normal(wavelength, sigma)

reflectance_dirty = reflectance_clean + noise

#establish initial guess using grid search (reflectance has multiple false minima, so curve_fit needs to be on the absolute min)

#fit curve using curve_fit()

#plots