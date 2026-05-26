import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp

from util._250410u_gas_type import _get_air_type
from util._250624u_pulse_shape import _get_pulse_shape
from util._230113u_plt_FWHM import _plt_FWHM2
from util._230113u_plt_FWHM import _plt_FWHM3
from matplotlib.ticker import ScalarFormatter
from util._221121u_find_FWHM import _find_FWHM2
from scipy import signal

Com_I = pd.read_excel('C://Users//Administrator//OneDrive//桌面//强度值.xlsx', sheet_name='Sheet1', usecols='B',header=None)
Com_I = np.array(Com_I.iloc[:,0].to_list())
t = pd.read_excel('C://Users//Administrator//OneDrive//桌面//强度值.xlsx', sheet_name='Sheet1', usecols='A',header=None)
t = np.array(t.iloc[:,0].to_list())*1e-15
dT = t[1]-t[0]
m1 = len(t)
w = np.arange(-np.pi/dT,np.pi/dT,2*np.pi/m1/dT)
w = np.array(w)
Com_I = np.abs(Com_I)
Com_I = np.sqrt(Com_I)
Com_I = Com_I/np.max(Com_I)

Com_p = pd.read_excel('C://Users//Administrator//OneDrive//桌面//相位值.xlsx', sheet_name='Sheet1', usecols='A',header=None)
Com_p = np.array(Com_p.iloc[:,0].to_list())
Com_A = Com_I*np.exp(1j*Com_p*np.pi/180)
l_step = 3
G = np.linspace(-4e-30,-1e-30,500)
# c = 3e8
# m1 = len(t)
# print("m1: ", m1)

# """
# 拓展时间窗口
# """
# n = 2**13
# wavelength = 800e-9
# twidth = float(wavelength * n/ 2 /c)
# T = np.linspace(-twidth / 2, twidth / 2, n)
# dt = T[1]-T[0]
# N = int((n-m1)/2)
# iv = np.zeros(N)
# Com_I = np.concatenate((iv,Com_I,iv))
# Com_p = np.concatenate((iv,Com_p,iv))
# Com_A = Com_I*np.exp(1j*Com_p*np.pi/180)
# m1 = len(T)
# w = np.arange(-np.pi/dt,np.pi/dt,2*np.pi/m1/dt)
# w = np.array(w)
# lamda = 2 * np.pi * c / w
# Com_w = np.fft.fftshift(np.fft.fft(Com_A))
# lamda_min = 1*1e-9
# lamda_max = 1600*1e-9
# index_min = np.argmin(np.abs(lamda - lamda_min))
# index_max = np.argmin(np.abs(lamda - lamda_max))
# lamda = lamda[index_max:index_min]
# lamda_interplot = np.flip(np.linspace(lamda[0], lamda[-1], n))
# lamda_interplot = lamda_interplot-400*1e-9
# print("lamda_interplot: ", lamda_interplot)
Com_w = np.fft.fftshift(np.fft.fft(Com_A))
for i in range(len(G)):
    GVD = G[i]
    TOD = 0
    Dt = 1j/2*GVD*w**2-1j/6*TOD*w**3
    D = np.exp(l_step*Dt)
    Com_w = Com_w*D
    Com_A = np.fft.ifft(np.fft.ifftshift(Com_w))
    Com_A = np.abs(Com_A)/np.max(np.abs(Com_A))
    plt.plot(t, Com_A**2)
    plt.xlabel('Time (s)')
    plt.ylabel('Intensity (a.u.)')
    #_plt_FWHM3(t, Com_A**2, 'fs', scientific_notation=False, color='r')
    print("No:",i)
    f = os.path.join('data\\mpc\\grating_plot\\', f'grating_plot_NO{i+1}.png')
    plt.savefig(f)
    plt.close()
    




