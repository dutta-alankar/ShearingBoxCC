# -*- coding: utf-8 -*-
"""
Created on Tue Feb 10 23:25:59 2026

@author: alankar
"""
import numpy as np
from scipy.interpolate import interp1d
from McGaughGalaxyModel import McGaughGalaxyModel

## useful constants
yr = 365 * 24 * 60**2
Myr = 1e6 * yr
pi = np.pi
pc = 3.0856775807e18
kpc = 1e3 * pc
Mpc = 1e3 * kpc
s = 1
cm = 1
K = 1
km = 1e5 * cm
mp = 1.67262192369e-24
me = 9.1093837e-28
mH = 1.6735e-24
kB = 1.3806505e-16
G = 6.6726e-8
H0 = 67.74
H0cgs = H0 * ((km / s) / Mpc)
dcrit0 = 3 * H0cgs**2 / (8.0 * pi * G)
MSun = 2.0e33
X_solar = 0.7110
Y_solar = 0.2741
Z_solar = 1.0 - (X_solar + Y_solar) # 0.0143

AH  = 1.008
AHe = 4.004
AZ  = 30.0

# Set the simulation parameters
chi  = 100
mach = 1.5
tcoolmBtcc = 0.1
Tcl = 2.0e+04 # K
metallicity = 1.0 # ZSun
gamma = 5/3.
ncl = 0.3 # cm^-3

wind_extent = 70 # Rcl
prp_extent  = 22 # Rcl
RclBdcell = 8

tcc = np.sqrt(chi)
dump_time = 1.0*tcc
analysis_time = 0.1*tcc
t_stop = 25*tcc

log_steps = 100

Xp = X_solar * (1 - metallicity * Z_solar) / (X_solar + Y_solar)
Yp = Y_solar * (1 - metallicity * Z_solar) / (X_solar + Y_solar)
Zp = metallicity * Z_solar

cooltable_name = "cooltable.dat"
LAMBDA = interp1d(*np.loadtxt(f"./{cooltable_name}", unpack=True), 
                  fill_value="extrapolate")
mu = 1./(2*(Xp/AH)+3*(Yp/AHe)+Zp*(0.5+1.0/AZ)) # 1./(2*Xp+0.75*Yp+0.5625*Zp)
nwind = ncl/chi
Twind = chi*Tcl
vwind = mach*np.sqrt(gamma*kB*Twind/(mu*mp))
Pwind = nwind*kB*Twind
Tmix  = np.sqrt(Tcl*Twind)
nmix  = np.sqrt(ncl*nwind)
Pmix  = nmix*kB*Tmix
nHmix = nmix*mu*(mp/mH)*Xp
tcoolmix = (1./(gamma-1))*Pmix/(nHmix*nHmix*LAMBDA(Tmix))
Rcl = vwind*tcoolmix/(np.sqrt(chi)*tcoolmBtcc)

UNIT_DENSITY = nwind*mu*mp
UNIT_LENGTH = Rcl
UNIT_VELOCITY = vwind

# Seems like GO estimate is less by a factor of 2
alpha = 1.0
Rgo  = 2 * (Tcl/1e4)**(5/2.)*mach/(((Pmix/kB)/1e3)*(LAMBDA(np.sqrt(chi)*Tcl)/10**-21.4) ) *(chi/100) * (alpha**-1) # pc
Rcl_est  = (tcoolmBtcc**-1) * Rgo # pc

print(f"UNIT_DENSITY  = {UNIT_DENSITY/(mu*mp):.2e} mu mp cm^-3 = {UNIT_DENSITY:.3e} g cm^-3")
print(f"UNIT_LENGTH   = {UNIT_LENGTH/pc:.2e} pc = {UNIT_LENGTH:.3e} cm")
print(f"UNIT_VELOCITY = {UNIT_VELOCITY/1.0e+05:.2e} km s^-1 = {UNIT_VELOCITY:.3e} cm s^-1")

position_along_galaxy_disc = 6 # 8.1220 # kpc
height_along_galaxy_disc   = 5.0 # kpc
model = McGaughGalaxyModel()
r_query = position_along_galaxy_disc # kpc
omega_at_r_query = model.get_omega(r_query) # km/s/kpc
q_at_r_query = model.get_q(r_query)
v_total_at_r_query = model.get_v_total(r_query)
cs_hot = np.sqrt(gamma*kB*Twind/(mu*mp))/(km/s) # km/s
scale_H = np.sqrt(2)*cs_hot/omega_at_r_query # kpc

print(f"OMEGA  = {((omega_at_r_query*km/s/kpc)/(UNIT_VELOCITY/UNIT_LENGTH)):.2e} code")
print(f"q   = {q_at_r_query:.2e}")
print(f"v_circ = {((v_total_at_r_query*km/s)/UNIT_VELOCITY):.2e} code")
print(f"height = {((height_along_galaxy_disc*kpc)/UNIT_LENGTH):.2e} code")
print(f"scale_H = {scale_H:.2e} kpc = {((scale_H*kpc)/UNIT_LENGTH):.2e} code")
print(f"cs_back = {cs_hot:.2e} km/s = {(cs_hot*(km/s)/UNIT_VELOCITY):.2e} code")
print(f"Rcl = {Rcl/pc:.2e} pc")
bal_H = vwind/((omega_at_r_query*km/s/kpc)) # cm
print(f"ballistic height = {bal_H/pc:.2e} pc = {bal_H/UNIT_LENGTH:.2e} code")