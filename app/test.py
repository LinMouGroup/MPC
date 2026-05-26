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
n = 2**13
twidth = float(wavelength * n/ 2 /c)
print("twidth: ", twidth)
w0 = 2 * np.pi * c / wavelength
T = np.linspace(-twidth / 2, twidth / 2, n)
print("T: ", T)
dT = T[1] - T[0]
m1 = len(T)

"""
\item 根据奈奎斯特采样定律生成频率序列
"""
w = np.linspace(-np.pi/dT,np.pi/dT,n)



M = len(T)
l_step = 4
GVD1 = -4e-28#正传
GVD2 = 4e-28#反传
Dt = 1j/2*GVD1*w**2
D = np.exp(l_step*Dt)#相反色散
p1 = 150
rep_rate = 10000
u = p1/rep_rate
step = 6000
r=500*1e-6
n2 = 0.37E-24*0.2
Aeff = np.pi*r**2*0.476574
gamma = n2 * w0 / c/Aeff
s = gamma/w0
L = 5
A,C = _get_pulse_shape('chirp',T,t0,L,s,u)
A = A#*np.exp(-1j*3e27*T**2)
phase0 = np.angle(A)
phase0 = np.unwrap(phase0)
Aw0 = np.fft.fftshift(np.fft.fft(A))
At0 = np.fft.ifft(np.fft.ifftshift(Aw0))
phase = np.angle(At0)
phase = np.unwrap(phase)

ax1 = plt.gca()
ax1.plot(T,A,T,At0)
ax1.set_xlabel('Time (s)')
ax1.set_ylabel('Amplitude (arb. units)')
ax1.set_xlim(-4e-13,4e-13)
ax2 = ax1.twinx()
ax2.plot(T,phase,T,phase0)
plt.grid()
plt.show()

# plt.figure(figsize=(12,9),constrained_layout=True)
# ax1 = plt.gca()
# #ax1.plot(T,A,T,Ae1,T,At2,T,At1)
# ax1.plot(T,Ap,T,App)
# #ax1.legend(['Original pulse','Forward scattered pulse','Backward scattered pulse','Forward scattered and backward scattered pulse'])
# ax1.set_xlabel('Time (s)')
# ax1.set_ylabel('Amplitude (arb. units)')
# ax1.set_title('Original pulse')
# ax1.grid()
# ax1.set_xlim(-4e-12,4e-12)
# ax2 = ax1.twinx()
# ax2.plot(T,dp,'g',linewidth = 1.5)
# ax2.set_ylabel('chirp',color='g')
# ax2.tick_params(axis='y', labelcolor='g')
# plt.show()