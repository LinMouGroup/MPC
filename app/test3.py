import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import os
from util._230113u_plt_FWHM import _plt_FWHM2
from util._230113u_plt_FWHM import _plt_FWHM3
from matplotlib.ticker import ScalarFormatter
from util._221121u_find_FWHM import _find_FWHM2
from util._250624u_pulse_shape import _get_pulse_shape

t0 = 30e-15
wavelength = 800e-9
c = 3e8
dT = 1e-16
n = 2**13
twidth = n*dT
print("twidth: ", twidth)
T = np.linspace(-twidth/2,twidth/2,n)
m1 = len(T)
w0 = 2 * np.pi * c / wavelength

"""
\item 根据奈奎斯特采样定律生成频率序列
"""
w = np.linspace(-np.pi/dT,np.pi/dT,n)

A = pd.read_excel('data\\mpc\\articel\\Plot_Data of gaussian.xlsx', sheet_name='Sheet1', usecols='B',dtype=complex)
A = np.array(A.iloc[:,0].to_list())
Ar = np.real(A)
print("Ar: ", Ar)
Ai = np.imag(A)
print("Ai: ", Ai)


l_step = 3
G = np.linspace(-2e-29,-1e-29,500)
for i in range(len(G)):

    TOD = 0
    GVD = G[i]
    Aw = np.fft.fftshift(np.fft.fft(A))
    Dt = 1j/2*GVD*w**2-1j/6*TOD*w**3
    D = np.exp(l_step*Dt)
    Aw = Aw*D
    At = np.fft.ifft(np.fft.ifftshift(Aw))
    At = np.abs(At)/np.max(np.abs(At))
    plt.figure(figsize=(6,9),constrained_layout=True)
    plt.plot(T,At**2)
    plt.xlabel("Time (s)")
    plt.ylabel("Amplitude")
    plt.xlim(-3e-14,3e-14)

    _plt_FWHM3(T, At**2, 'fs', scientific_notation=False, color='r')

    #plt.tight_layout()
    f = os.path.join('data\\mpc\\grating_plot\\', f'grating_plot_NO{i+1}.png')
    plt.savefig(f)
    plt.close()


# Atr = np.real(At)
# print("Atr: ", Atr)
# Ati = np.imag(At)
# print("Ati: ", Ati)

# plt.subplot(1,2,1)
# plt.plot(T,Ar)
# plt.xlim(-8e-14,8e-14)
# plt.xlabel("Time (s)")
# plt.ylabel("real(A)")
# plt.subplot(1,2,2)
# plt.plot(T,Atr)
# plt.xlim(-8e-14,8e-14)
# plt.xlabel("Time (s)")