import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from util._230113u_plt_FWHM import _plt_FWHM
from util._230113u_plt_FWHM import _plt_FWHM3
from matplotlib.ticker import ScalarFormatter
from util._221121u_find_FWHM import _find_FWHM2

"""
初始脉冲生成
"""
n = 2**13
wavelength = 1030e-9
c = 299.792458
t0 = 2.6e3
twidth = 10e6
w0 = 2 * np.pi * c / wavelength
T = np.linspace(-twidth / 2, twidth / 2, n)
dT = T[1] - T[0]
m1 = len(T)
w = np.arange(-np.pi/dT,np.pi/dT,2*np.pi/m1/dT)
w = np.array(w)
z=0.1
GVD = 3.15e10
A = t0/np.sqrt(t0**2-1j*GVD*z)*np.exp(-T**2/2/(t0**2-1j*GVD*z))
A = np.abs(A)**2
A = A/np.max(A)
plt.plot(T, A)
plt.xlabel('Time (s)')
plt.ylabel('Amplitude')
_plt_FWHM(T, A,'fs')
plt.show()


# A = np.exp(-4*np.log(2)*(T/t0)**2)
# A = A/np.max(A)
# plt.plot(T, A)
# plt.xlabel('Time (s)')
# plt.ylabel('Amplitude')
# plt.title('Initial Pulse')
# _plt_FWHM3(T, A,'fs')
# plt.show()
# """
# 添加初始啁啾
# """
# l_step = 5
# Aw0 = np.fft.fftshift(np.fft.fft(A))
# GVD = 3e-24
# TOD = 0
# Dt = 1j/2*GVD*w**2-1j/6*TOD*w**3
# D = np.exp(l_step*Dt)
# Aw0 = Aw0 * D
# A0 = np.fft.ifft(np.fft.ifftshift(Aw0))
# A0 = A0/np.max(A0)

# plt.plot(T, A0)
# plt.xlabel('Time (s)')
# plt.ylabel('Amplitude')
# plt.title('Initial Pulse')
# _plt_FWHM3(T, A0,'fs')
# plt.show()

