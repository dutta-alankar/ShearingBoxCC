# -*- coding: utf-8 -*-
"""
Created on Wed Feb 18 14:08:59 2026

@author: alankar
"""
import numpy as np
from scipy.interpolate import interp1d
import matplotlib
import matplotlib.pyplot as plt

dark = False

## Plot Styling
matplotlib.rcParams["xtick.direction"] = "in"
matplotlib.rcParams["ytick.direction"] = "in"
matplotlib.rcParams["xtick.top"] = False
matplotlib.rcParams["ytick.right"] = True
matplotlib.rcParams["xtick.minor.visible"] = True
matplotlib.rcParams["ytick.minor.visible"] = True
matplotlib.rcParams["axes.grid"] = True
matplotlib.rcParams["grid.linestyle"] = ":"
matplotlib.rcParams["grid.linewidth"] = 0.8
matplotlib.rcParams["grid.color"] = "gray"
matplotlib.rcParams["grid.alpha"] = 0.3
matplotlib.rcParams["lines.dash_capstyle"] = "round"
matplotlib.rcParams["lines.solid_capstyle"] = "round"
matplotlib.rcParams["legend.handletextpad"] = 0.4
matplotlib.rcParams["axes.linewidth"] = 1.0
matplotlib.rcParams["lines.linewidth"] = 3.5
matplotlib.rcParams["ytick.major.width"] = 1.2
matplotlib.rcParams["xtick.major.width"] = 1.2
matplotlib.rcParams["ytick.minor.width"] = 1.0
matplotlib.rcParams["xtick.minor.width"] = 1.0
matplotlib.rcParams["ytick.major.size"] = 11.0
matplotlib.rcParams["xtick.major.size"] = 11.0
matplotlib.rcParams["ytick.minor.size"] = 5.0
matplotlib.rcParams["xtick.minor.size"] = 5.0
matplotlib.rcParams["xtick.major.pad"] = 10.0
matplotlib.rcParams["xtick.minor.pad"] = 10.0
matplotlib.rcParams["ytick.major.pad"] = 6.0
matplotlib.rcParams["ytick.minor.pad"] = 6.0
matplotlib.rcParams["xtick.labelsize"] = 26.0
matplotlib.rcParams["ytick.labelsize"] = 26.0
matplotlib.rcParams["axes.titlesize"] = 24.0
matplotlib.rcParams["axes.labelsize"] = 28.0
matplotlib.rcParams["axes.labelpad"] = 8.0
plt.rcParams["font.size"] = 28
matplotlib.rcParams["legend.handlelength"] = 2
matplotlib.rcParams['legend.title_fontsize'] = '22'
# matplotlib.rcParams["figure.dpi"] = 200
matplotlib.rcParams["axes.axisbelow"] = True
matplotlib.rcParams["figure.figsize"] = (13,10)

if dark:
    plt.style.use('dark_background')
colors = ["black", "yellowgreen", "steelblue", "darkorchid", "plum", "goldenrod", "crimson"]
cmap_name = "gist_rainbow" #earth_r"

cooltable_name = "cooltable.dat"
cooltable_T, cooltable_Lam = np.loadtxt(f"./{cooltable_name}", unpack=True)
LAMBDA = interp1d(cooltable_T, cooltable_Lam, 
                  fill_value="extrapolate")
T_floor = 2.0e+04
T_ceil  = 2.0e+06
power = 12

temperature = np.logspace(3.8, 6.8, 1000)
cool = LAMBDA(temperature)*(1-1/np.cosh((temperature/T_floor)**power))*(1/np.cosh((temperature/T_ceil)**power))

plt.plot(temperature, cool)
plt.plot(cooltable_T, cooltable_Lam, color="k", linestyle="--")
plt.xscale("log")
plt.yscale("log")
plt.ylim(ymin=4.0e-23, ymax=6.0e-22)
plt.xlim(xmin=9.0e+03, xmax=3.0e+06)
plt.xlabel(r"Temperature [K]")
plt.ylabel(r"$\Lambda (T)$ [${\rm erg.cm^3.s^{-1}}$]")
plt.show()